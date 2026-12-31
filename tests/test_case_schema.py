"""Dependency-free schema structure and native-parser key drift checks.

This is not a second JSON Schema validator. Full Draft 2020-12 qualification
is an explicit optional step in verify_case_schema.py; CI also exercises the
real native parser and prepared plans, rather than interpreting a Python DSL.
"""
import argparse
import json
from pathlib import Path
import re
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
SOURCE_ROOT = ROOT
SCHEMA = ROOT / 'docs/schema/eonsim-case-v1.schema.json'
PHYSICS = {'poisson', 'fluid', 'solid', 'motion', 'fsi', 'scalar2d', 'stokes2d', 'scalar3d', 'fixed_interface', 'thermoelastic', 'heat_mass3d'}


def walk(value, path=()):
    yield path, value
    if isinstance(value, dict):
        for key, item in value.items():
            yield from walk(item, path + (key,))
    elif isinstance(value, list):
        for index, item in enumerate(value):
            yield from walk(item, path + (index,))


def native_keys(source):
    """Inventory every literal allowed-key list, including helper call sites."""
    expression = re.compile(r'\bkeys\(\s*[^,]+,\s*\{([^}]+)\},\s*([^;]+?)\);', re.S)
    result = []
    # Root selectors now live in the typed model registry. Keep the older
    # keys(root, ...) extraction for --source-root comparisons with old tags.
    if 'PhysicsModel select_model(' in source:
        registry = re.search(r'\bmodels\s*\{(.*?)\};', source, re.S)
        common = re.search(r'\bcommon\s*\{([^}]*)\};', source)
        if not registry or not common:
            raise AssertionError('Cannot inventory registered physics and common case keys')
        entries = re.findall(r'\{\s*"(\w+)"\s*,\s*PhysicsModel::(\w+)\s*\}', registry[1])
        if sorted(entries) != sorted((key, key) for key in PHYSICS):
            raise AssertionError(f'Physics selector mismatch or duplicate: {entries}')
        names = [key for key, _ in entries] + re.findall(r'"(\w+)"', common[1])
        if len(names) != len(set(names)):
            raise AssertionError('Common case keys and model selectors must be disjoint')
        result.append(dict(location='"case"', keys=sorted(names)))
    for match in expression.finditer(source):
        names = re.findall(r'"([^"\\]*)"', match[1])
        if names:
            result.append(dict(location=' '.join(match[2].split()), keys=sorted(names)))
    if not result:
        raise AssertionError('No native keys() sites found; update the key inventory extractor')
    return result


def schema_key_sets(schema):
    return {frozenset(item['properties']) for _, item in walk(schema)
            if isinstance(item, dict) and item.get('type') == 'object' and 'properties' in item}


class SchemaStructure(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.schema = json.loads(SCHEMA.read_text(), parse_constant=lambda value: (_ for _ in ()).throw(ValueError(value)))
        cls.source = (SOURCE_ROOT / 'src/core/config.cpp').read_text()

    def test_single_version_and_physics(self):
        schema = self.schema
        self.assertEqual(schema['$schema'], 'https://json-schema.org/draft/2020-12/schema')
        self.assertEqual(schema['properties']['schema_version'], {'type': 'integer', 'const': 1, 'default': 1})
        self.assertEqual(set(schema['required']), {'mesh', 'output'})
        self.assertEqual({branch['required'][0] for branch in schema['oneOf']}, PHYSICS)
        self.assertEqual(len(schema['oneOf']), len(PHYSICS))
        self.assertFalse(schema['additionalProperties'])

    def test_all_references_are_local_and_resolve(self):
        references = []
        for path, item in walk(self.schema):
            if not isinstance(item, dict) or '$ref' not in item:
                continue
            value = item['$ref']
            self.assertTrue(value.startswith('#/$defs/'), (path, value))
            self.assertIn(value[len('#/$defs/'):], self.schema['$defs'], (path, value))
            references.append(value)
        self.assertGreater(len(references), 40)

    def test_native_allowed_keys_are_represented(self):
        represented = schema_key_sets(self.schema)
        missing = [site for site in native_keys(self.source) if frozenset(site['keys']) not in represented]
        self.assertFalse(missing, f'Native keys are absent or stale in the JSON Schema: {missing}')

    def test_named_native_scopes_have_exact_keys(self):
        inventory = {site['location']: set(site['keys']) for site in native_keys(self.source)}
        for source_name, schema_name in (
            ('case', None), ('poisson', 'poisson'), ('fluid', 'fluid'), ('solid', 'solid'),
            ('solid.load_control', 'solidLoadControl'), ('solid.arc_length', 'solidArcLength'),
            ('solid.boundaries.follower_pressure', 'solidFollowerPressure'),
            ('thermoelastic', 'thermoelastic'), ('thermoelastic.thermal_boundaries', 'thermalBoundary'),
            ('motion', 'motion'), ('fsi', 'fsi'), ('fsi.domains', 'fsiDomains'),
            ('fsi.inlet', 'fsiInlet'), ('fsi.inlet.flow_rate', 'flowRate'),
            ('fixed_interface', 'fixedInterface'), ('stokes2d', 'stokes2d'), ('scalar3d', 'scalar3d'), ('scalar2d', 'scalar2d'),
            ('heat_mass3d', 'heat_mass3d'),
            ('solver', 'solver'), ('time', 'time'), ('time_control', 'timeControl'), ('layout', 'layout')):
            scope = self.schema if schema_name is None else self.schema['$defs'][schema_name]
            self.assertEqual(set(scope['properties']), inventory['"' + source_name + '"'], source_name)

    def test_fixed_function_shapes_and_supported_representations(self):
        definitions = self.schema['$defs']
        for count in (6, 10):
            polynomial = definitions[f'polynomial{count}']['oneOf'][1]['properties']['polynomial']
            self.assertEqual((polynomial['minItems'], polynomial['maxItems']), (count, count))
        props = definitions['scalar3d']['properties']
        self.assertEqual(props['degree']['enum'], [1, 2, 3])
        self.assertEqual(props['assembly']['enum'], ['assembled', 'partial_assembly'])
        self.assertNotIn('basis', props)
        self.assertEqual(definitions['stokes2d']['properties']['velocity_basis']['enum'], ['nodal', 'hierarchical'])

    def test_heat_mass3d_fields_and_steps(self):
        definitions = self.schema['$defs']
        model = definitions['heat_mass3d']
        props = model['properties']
        self.assertEqual(set(model['required']), {'heat_capacity', 'conductivity', 'diffusivity',
                                                 'temperature_boundaries', 'concentration_boundaries'})
        self.assertEqual(props['mode']['default'], 'steady')
        self.assertEqual(model['if']['properties']['mode']['const'], 'transient')
        transient = {'dt', 'steps', 'initial_temperature', 'initial_concentration'}
        self.assertEqual(set(model['then']['required']), transient)
        self.assertEqual({key['required'][0] for key in model['else']['not']['anyOf']}, transient)
        self.assertEqual((props['velocity']['minItems'], props['velocity']['maxItems']), (3, 3))
        for key in ('heat_capacity', 'conductivity', 'diffusivity', 'dt'):
            self.assertEqual(props[key]['exclusiveMinimum'], 0)
        for key in ('temperature_boundaries', 'concentration_boundaries'):
            self.assertEqual(props[key]['$ref'], '#/$defs/heatMassBoundaries')
        self.assertEqual(definitions['heatMassBoundaries']['items']['required'], ['value'])

    def test_standalone_fluid_coupling_defaults(self):
        definitions = self.schema['$defs']
        props = definitions['fluid']['properties']
        self.assertEqual(props['coupling']['enum'], ['monolithic', 'piso', 'simple', 'chorin', 'ipcs', 'ripcs'])
        self.assertEqual(props['coupling']['default'], 'monolithic')
        self.assertEqual(props['piso_correctors'], dict(type='integer', minimum=2, maximum=10, default=2))
        self.assertEqual(props['pressure_relaxation'], dict(type='number', exclusiveMinimum=0, maximum=1, default=.3))
        for model in PHYSICS - {'fluid'}:
            definition = self.schema['properties'][model]['$ref'].split('/')[-1]
            self.assertTrue({'coupling', 'piso_correctors', 'pressure_relaxation'}.isdisjoint(definitions[definition]['properties']))

    def test_schema_has_no_environment_paths_or_nonstandard_validation_keywords(self):
        allowed = {'$schema', '$ref', '$defs', 'title', 'description', 'type', 'properties',
                   'additionalProperties', 'required', 'enum', 'const', 'default', 'oneOf', 'anyOf',
                   'allOf', 'not', 'if', 'then', 'else', 'minimum', 'maximum', 'exclusiveMinimum',
                   'exclusiveMaximum', 'minLength', 'pattern', 'items', 'prefixItems', 'contains', 'minItems',
                   'maxItems', 'uniqueItems', 'minProperties'}
        for path, item in walk(self.schema):
            if isinstance(item, str):
                self.assertNotIn('/workspace/', item)
            if isinstance(item, dict) and (not path or path[-1] not in ('properties', '$defs')):
                self.assertLessEqual(set(item), allowed, path)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument('--source-root', type=Path, default=ROOT)
    parser.add_argument('--list-native-keys', action='store_true')
    args, remaining = parser.parse_known_args()
    SOURCE_ROOT = args.source_root.resolve()
    if args.list_native_keys:
        print(json.dumps(native_keys((SOURCE_ROOT / 'src/core/config.cpp').read_text()), indent=2))
    else:
        unittest.main(argv=[sys.argv[0], *remaining])
