"""Incremental CI selection/receipts: standard library only, no numerical builds."""
import contextlib
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
import urllib.request
import zipfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'scripts/cloud'))
import selection as s
import receipt as r

POLICY = s.load_policy()
CONTEXT = dict(repository='owner/repo', pr=1, base='a'*40, head='b'*40,
               commit='c'*40, tree='d'*40, fingerprint='policy', run_id=20)


def receipt(names=('poisson_verification',)):
    return dict(schema=1, **{**CONTEXT, 'run_id': 10}, status='passed', covered=list(names),
                origins={n: {'release': dict(run_id=10, commit='c'*40)} for n in names})


def summary(mode, names=('poisson_verification',)):
    return dict(status='passed', commit=CONTEXT['commit'], dirty=False, mode=mode,
                petsc='3.23.7', lock_sha256='lock', tests=[dict(name=n, status='passed',
                exit_code=0, timeout=False) for n in names])


class SelectionTests(unittest.TestCase):
    def test_topology_optimization_coverage(self):
        self.assertEqual(s.classify(['src/topopt/halo.cpp'], POLICY)['tests'],
                         ['topopt_halo_mpi1', 'topopt_halo_mpi2', 'topopt_verification'])
        for path in ('src/physics/solid.cpp', 'include/eonsim/config.hpp', 'cases/topopt/cantilever.yaml'):
            self.assertIn('topopt_verification', s.classify([path], POLICY)['tests'])

    def test_heat_mass3d_element_and_native_driver(self):
        element, driver = 'heat_mass3d_element', 'heat_mass3d_verification'
        self.assertEqual(POLICY['tests'][element], dict(targets=['verify_heat_mass3d_element'], ranks=[1]))
        self.assertEqual(POLICY['tests'][driver], dict(targets=['eonsim'], ranks=[1, 2]))
        for path in ('src/physics/heat_mass3d_element.cpp', 'include/eonsim/heat_mass3d_element.hpp',
                     'include/eonsim/heat_mass3d_config.hpp', 'src/fem/scalar3d_element.cpp',
                     'cmake/EONSimModules.cmake', 'cmake/EONSimTests.cmake'):
            with self.subTest(path=path):
                self.assertTrue({element, driver} <= set(s.classify([path], POLICY)['tests']))
        for path in ('src/physics/heat_mass3d.cpp', 'include/eonsim/heat_mass3d.hpp', 'src/main.cpp',
                     'src/core/config.cpp', 'include/eonsim/config.hpp', 'src/algebra/linear_system.cpp',
                     'include/eonsim/linear_system.hpp', 'cases/scalar3d/hex_prism.msh',
                     'cases/heat_mass3d/steady_patch.yaml', 'cases/heat_mass3d/closed_reaction.yaml'):
            with self.subTest(path=path):
                self.assertIn(driver, s.classify([path], POLICY)['tests'])
        boundary = s.classify(['src/physics/scalar3d_boundary.hpp'], POLICY)['tests']
        self.assertTrue({driver, 'scalar3d_verification', 'case_schema'} <= set(boundary))
        self.assertEqual(s.classify(['tests/verify_heat_mass3d_element.cpp'], POLICY)['tests'], [element])
        self.assertEqual(s.classify(['tests/verify_heat_mass3d.py'], POLICY)['tests'], [driver])

    def test_isolated_grad_div_verification(self):
        for path in ('tests/data/svfsi_grad_div_lumen.tet','tests/verify_svfsi_grad_div.cpp',
                     'src/physics/fsi_element.cpp','src/physics/fsi/state.cpp'):
            selected=s.classify([path],POLICY)['tests']
            self.assertIn('fsi_svfsi_grad_div',selected)
            self.assertIn('verify_svfsi_grad_div',s.targets_for(selected,POLICY['tests']))

    def test_frozen_pressure_map_selects_all_ownership_counts(self):
        names = {f'frozen_owner_exchange_mpi{r}' for r in (1, 2, 4)}
        for suffix in ('cpp', 'py'):
            selected = s.classify([f'tests/verify_frozen_owner_exchange.{suffix}'], POLICY)
            self.assertEqual(set(selected['tests']), names)
            self.assertEqual(s.targets_for(selected['tests'], POLICY['tests']), ['verify_frozen_owner_exchange'])

    def test_pipe3d_capture_and_independent_checks(self):
        for file in ('scripts/pipe3d_frozen_capture.py', 'tests/verify_pipe3d_frozen_schur.py',
                     'tests/pipe3d_frozen_schur.cpp', 'src/algebra/linear/linear_callbacks.cpp',
                     'src/algebra/nonlinear/nonlinear_workspace.cpp'):
            self.assertIn('pipe3d_frozen_schur_mpi2', s.classify([file], POLICY)['tests'])
        data = 'docs/research/data/fsi-benchmark-01/'
        for file, test in [('residual_terms.py', 'test_residual_terms.py'),
                           ('audit_eonsim_history.py', 'test_audit_eonsim_history.py'),
                           ('next-schur-validation/verify_frozen_schur.py',
                            'next-schur-validation/test_frozen_schur.py')]:
            self.assertIn(data + test, s.classify([data + file], POLICY)['python'])

    def test_docs_and_website_do_not_run_numerics(self):
        got=s.classify(['README.md','docs/development/CODEX_PROGRESS.md','website/package.json'],POLICY)
        self.assertEqual(got['tests'],[])
        self.assertEqual(got['python'],[])

    def test_ci_pipeline_uses_one_smoke_case_and_script_checks(self):
        got=s.classify(['scripts/cloud/validate.py','.github/workflows/core-numerics.yml'],POLICY)
        self.assertEqual(got['tests'],['poisson_verification'])
        self.assertEqual(got['python'],['tests/test_ci_selection.py','tests/test_cloud_evidence.py'])

    def test_dense_pc_reproductions(self):
        balanced = 'docs/research/reproductions/balanced_projection.py'
        trace = 'docs/research/reproductions/trace_schur.py'
        # The trace reference imports the balanced correction.
        for path, scripts in [(balanced, [balanced, trace]), (trace, [trace]),
                              ('src/algebra/pc_plan.cpp', [balanced, trace]),
                              ('tests/verify_pc_plan.cpp', [balanced, trace])]:
            with self.subTest(path=path):
                selected = s.classify([path], POLICY)
                self.assertEqual(selected['python'], scripts)
                if path.endswith('.cpp'):
                    self.assertTrue({'pc_plan_mpi1', 'pc_plan_mpi2', 'pc_plan_mpi4'} <= set(selected['tests']))
                else:
                    self.assertEqual(selected['tests'], [])

    @patch.dict(os.environ, {'GITHUB_ACTIONS':'true', 'GH_TOKEN':'fixture'}, clear=True)
    @patch.object(s.subprocess, 'run')
    def test_trace_reference_installs_only_numpy_on_hosted_runner(self, run):
        trace = 'docs/research/reproductions/trace_schur.py'
        scripts = s.classify([trace], POLICY)['python']
        s.check_scripts(scripts)
        install, execute = run.call_args_list
        self.assertEqual([arg for arg in install.args[0] if '==' in arg], ['numpy==1.26.4'])
        self.assertEqual(execute.args[0], [sys.executable, str(ROOT/trace)])
        self.assertEqual(install.args[0][-2], execute.kwargs['env']['PYTHONPATH'])
        for call in run.call_args_list:
            self.assertNotIn('GH_TOKEN', call.kwargs['env'])
            self.assertTrue(call.kwargs['check'])

    def test_form_graph_selects_all_ownership_shapes(self):
        expected={"form_graph_mpi1","form_graph_mpi2","form_graph_mpi4"}
        for path in ("include/eonsim/form_graph.hpp","src/fem/form_graph.cpp","tests/verify_form_graph.cpp"):
            self.assertEqual(set(s.classify([path],POLICY)["tests"]),
                             expected if path.startswith("tests/") else expected|{"stokes2d_verification","stokes2d_layout","reference_interface","nonmatching_fsi","scalar_hex_verification","meshopt_curved_hex_mpi2"})

    def test_scalar_does_not_run_unrelated_fsi(self):
        got=s.classify(['src/physics/scalar2d.cpp'],POLICY)['tests']
        self.assertEqual(set(got),{'case_schema','scalar_time_robin','scalar_time_robin_restart','scalar_time_reaction','scalar_time_reaction_restart','scalar_time_series','scalar_time_series_restart','scalar_source_regions','scalar_source_regions_restart','scalar_cubic_data','scalar_cubic_data_restart','scalar_affine_robin','scalar_affine_robin_restart','scalar_affine_diffusion','scalar_affine_diffusion_restart','scalar_affine_reaction','scalar_affine_reaction_restart','scalar_affine_capacity','scalar_affine_capacity_restart','scalar_reaction','scalar_reaction_restart','scalar_capacity','scalar_capacity_restart','scalar_assembly','element2d_oracles','scalar2d_space','scalar2d_time','scalar2d_failure',
                                   'scalar_materials_space','scalar_materials_restart','scalar_materials_failure'})

    def test_shared_fluid_kernel_includes_coupled_users(self):
        got=s.classify(['src/physics/fluid_element.cpp'],POLICY)['tests']
        self.assertTrue({'fluid_element_jacobian','domains_verification','fsi_element_jacobian','ale_time_verification'} <= set(got))
        self.assertNotIn('scalar2d_space',got)

    def test_shared_scalar_modules_cover_both_space_drivers(self):
        required={'scalar2d_space','scalar2d_time','scalar2d_failure',
                  'scalar_p2_verification','scalar_p2_time','scalar_p2_restart','scalar_p2_failure',
                  'scalar_materials_space','scalar_materials_restart','scalar_materials_failure'}
        for path,oracle in (
            ('src/fem/scalar_element.cpp','scalar_operator_oracles'),
            ('src/physics/scalar_operators.cpp','scalar_operator_oracles'),
            ('src/fem/scalar_space.cpp','scalar_space_oracles_mpi2'),
            ('include/eonsim/scalar_material.hpp','scalar_operator_oracles'),
            ('src/physics/scalar_material_plan.cpp','scalar_operator_oracles'),
        ):
            with self.subTest(path=path):
                got=set(s.classify([path],POLICY)['tests'])
                self.assertTrue(required | {oracle} <= got)
                self.assertNotIn('fsi_tube',got)

    def test_scalar_assembly_maps_both_drivers_and_failure_fixture(self):
        required={'case_schema','scalar_time_robin','scalar_time_robin_restart','scalar_time_reaction','scalar_time_reaction_restart','scalar_time_series','scalar_time_series_restart','scalar_source_regions','scalar_source_regions_restart','scalar_cubic_data','scalar_cubic_data_restart','scalar_affine_robin','scalar_affine_robin_restart','scalar_affine_diffusion','scalar_affine_diffusion_restart','scalar_affine_reaction','scalar_affine_reaction_restart','scalar_affine_capacity','scalar_affine_capacity_restart','scalar_reaction','scalar_reaction_restart','scalar_capacity','scalar_capacity_restart','scalar_assembly','scalar2d_space','scalar2d_time','scalar2d_failure',
                  'scalar_p2_verification','scalar_p2_time','scalar_p2_restart','scalar_p2_failure',
                  'scalar_materials_space','scalar_materials_restart','scalar_materials_failure'}
        for path in ('src/physics/scalar_assembly.cpp','src/physics/scalar_assembly.hpp'):
            with self.subTest(path=path):
                got=set(s.classify([path],POLICY)['tests'])
                self.assertEqual(got,required)
        for path in ('src/physics/scalar2d.cpp','src/physics/scalar_p2.cpp',
                     'tests/verify_scalar_materials.py','cases/scalar2d/generate.py',
                     'tests/verify_scalar_assembly.py','tests/verify_scalar_assembly_compatibility.py'):
            self.assertIn('scalar_assembly',s.classify([path],POLICY)['tests'])

    def test_cpp_and_python_test_files_select_all_registered_variants(self):
        self.assertEqual(s.classify(['tests/verify_pc_plan.cpp'],POLICY)['tests'],
                         ['pc_plan_mpi1','pc_plan_mpi2','pc_plan_mpi4'])
        self.assertEqual(s.classify(['tests/verify_fsi_time.py'],POLICY)['tests'],
                         ['fsi_alpha_verification','fsi_time_verification'])

    def test_regional_capacity_covers_numeric_and_identity_contracts(self):
        required={'scalar_capacity','scalar_capacity_restart'}
        for path in ('include/eonsim/config.hpp','src/core/config.cpp',
                     'src/physics/scalar_material_plan.hpp','src/physics/scalar_material_plan.cpp',
                     'src/physics/scalar2d.cpp','src/physics/scalar_p2.cpp',
                     'include/eonsim/time_integration.hpp','include/eonsim/time_step.hpp',
                     'include/eonsim/scalar_material.hpp','src/fem/scalar_element.cpp',
                     'include/eonsim/checkpoint.hpp','src/io/checkpoint.cpp',
                     'tests/verify_scalar_capacity.py','tests/verify_scalar_materials.py',
                     'cases/scalar2d/layered_capacity.yaml','cases/scalar2d/layered_capacity.msh',
                     'cmake/EONSimTests.cmake'):
            with self.subTest(path=path):
                self.assertTrue(required <= set(s.classify([path],POLICY)['tests']))
        self.assertEqual(s.classify(['tests/verify_scalar_capacity_restart.py'],POLICY)['tests'],
                         ['scalar_affine_capacity_restart', 'scalar_affine_diffusion_restart', 'scalar_affine_reaction_restart', 'scalar_affine_robin_restart', 'scalar_capacity_restart', 'scalar_cubic_data_restart', 'scalar_reaction_restart', 'scalar_source_regions_restart', 'scalar_time_reaction_restart', 'scalar_time_robin_restart', 'scalar_time_series_restart'])

    def test_reaction_covers_matrix_nullspace_and_restart_contracts(self):
        required={'scalar_reaction','scalar_reaction_restart'}
        for path in ('include/eonsim/config.hpp','src/core/config.cpp',
                     'src/physics/scalar_material_plan.hpp','src/physics/scalar_material_plan.cpp',
                     'src/physics/scalar_assembly.hpp','src/physics/scalar_assembly.cpp',
                     'include/eonsim/scalar_operators.hpp','src/physics/scalar_operators.cpp',
                     'src/physics/scalar2d.cpp','src/physics/scalar_p2.cpp',
                     'include/eonsim/time_integration.hpp','include/eonsim/time_step.hpp',
                     'include/eonsim/checkpoint.hpp','src/io/checkpoint.cpp',
                     'tests/verify_scalar_capacity.py','tests/verify_scalar_materials.py',
                     'cases/scalar2d/layered_reaction.yaml','cases/scalar2d/layered_capacity.msh',
                     'cmake/EONSimTests.cmake'):
            with self.subTest(path=path):
                self.assertTrue(required <= set(s.classify([path],POLICY)['tests']))
        self.assertEqual(s.classify(['tests/verify_scalar_reaction.py'],POLICY)['tests'],
                         ['scalar_affine_reaction', 'scalar_reaction', 'scalar_time_reaction_restart', 'scalar_time_robin_restart'])
        self.assertEqual(s.classify(['tests/verify_scalar_reaction_restart.py'],POLICY)['tests'],
                         ['scalar_affine_capacity_restart', 'scalar_affine_diffusion_restart', 'scalar_affine_reaction_restart', 'scalar_affine_robin_restart', 'scalar_cubic_data_restart', 'scalar_reaction_restart', 'scalar_source_regions_restart', 'scalar_time_reaction_restart', 'scalar_time_robin_restart', 'scalar_time_series_restart'])

    def test_affine_capacity_maps_point_values_and_identity_dependencies(self):
        required={'scalar_affine_capacity','scalar_affine_capacity_restart'}
        for path in ('include/eonsim/config.hpp','src/core/config.cpp',
                     'include/eonsim/scalar_material.hpp',
                     'src/physics/scalar_material_plan.hpp','src/physics/scalar_material_plan.cpp',
                     'src/physics/scalar_assembly.hpp','src/physics/scalar_assembly.cpp',
                     'src/physics/scalar2d.cpp','src/physics/scalar_p2.cpp',
                     'src/fem/scalar_element.cpp','include/eonsim/scalar_operators.hpp',
                     'include/eonsim/time_integration.hpp','include/eonsim/time_step.hpp',
                     'include/eonsim/checkpoint.hpp','src/io/checkpoint.cpp',
                     'tests/verify_scalar_capacity.py','tests/verify_scalar_materials.py',
                     'cases/scalar2d/generate.py','cases/scalar2d/affine_capacity.yaml',
                     'cases/scalar2d/layered_capacity.msh','cmake/EONSimTests.cmake'):
            with self.subTest(path=path):
                self.assertTrue(required <= set(s.classify([path],POLICY)['tests']))
        self.assertEqual(s.classify(['tests/verify_scalar_affine_capacity.py'],POLICY)['tests'],
                         ['scalar_affine_capacity', 'scalar_affine_diffusion', 'scalar_affine_reaction', 'scalar_affine_robin', 'scalar_cubic_data', 'scalar_cubic_data_restart', 'scalar_source_regions', 'scalar_source_regions_restart', 'scalar_time_reaction', 'scalar_time_reaction_restart', 'scalar_time_robin', 'scalar_time_robin_restart', 'scalar_time_series', 'scalar_time_series_restart'])
        self.assertEqual(s.classify(['tests/verify_scalar_affine_capacity_restart.py'],POLICY)['tests'],
                         ['scalar_affine_capacity_restart'])
        for path in ('tests/verify_scalar_capacity_restart.py','tests/verify_scalar_reaction_restart.py'):
            got=set(s.classify([path],POLICY)['tests'])
            self.assertIn('scalar_affine_capacity_restart',got)
            self.assertNotIn('scalar_affine_capacity',got)
        self.assertNotIn('scalar_affine_capacity',
                         s.classify(['tests/verify_scalar_reaction.py'],POLICY)['tests'])

    def test_affine_reaction_covers_point_values_identity_and_reference(self):
        required={'scalar_affine_reaction','scalar_affine_reaction_restart'}
        for path in ('include/eonsim/config.hpp','src/core/config.cpp',
                     'include/eonsim/scalar_material.hpp',
                     'src/physics/scalar_material_plan.hpp','src/physics/scalar_material_plan.cpp',
                     'src/physics/scalar_assembly.hpp','src/physics/scalar_assembly.cpp',
                     'src/physics/scalar2d.cpp','src/physics/scalar_p2.cpp',
                     'src/fem/scalar_element.cpp','include/eonsim/time_integration.hpp',
                     'include/eonsim/checkpoint.hpp','src/io/checkpoint.cpp',
                     'tests/verify_scalar_capacity.py','tests/verify_scalar_materials.py',
                     'cases/scalar2d/affine_reaction.yaml','cmake/EONSimTests.cmake'):
            with self.subTest(path=path):
                self.assertTrue(required <= set(s.classify([path],POLICY)['tests']))
        self.assertEqual(s.classify(['tests/verify_scalar_affine_reaction.py'],POLICY)['tests'],
                         ['scalar_affine_reaction'])
        self.assertEqual(s.classify(['tests/verify_scalar_affine_reaction_restart.py'],POLICY)['tests'],
                         ['scalar_affine_diffusion_restart', 'scalar_affine_reaction_restart', 'scalar_affine_robin_restart', 'scalar_cubic_data_restart', 'scalar_time_reaction_restart', 'scalar_time_robin_restart'])
        for path in ('tests/verify_scalar_affine_reaction.py','tests/verify_scalar_affine_capacity.py',
                     'tests/verify_scalar_reaction.py','tests/verify_scalar_capacity.py',
                     'tests/verify_scalar_materials.py','tests/test_scalar_affine_reaction_reference.py'):
            with self.subTest(path=path):
                self.assertIn('tests/test_scalar_affine_reaction_reference.py',
                              s.classify([path],POLICY)['python'])
        for path in ('tests/verify_scalar_capacity_restart.py','tests/verify_scalar_reaction_restart.py',
                     'tests/verify_scalar_assembly_compatibility.py'):
            self.assertIn('scalar_affine_reaction_restart',s.classify([path],POLICY)['tests'])

    def test_affine_diffusion_covers_spd_points_mms_and_identity(self):
        required={'scalar_affine_diffusion','scalar_affine_diffusion_restart'}
        for path in ('include/eonsim/config.hpp','src/core/config.cpp',
                     'include/eonsim/scalar_material.hpp',
                     'src/physics/scalar_material_plan.hpp','src/physics/scalar_material_plan.cpp',
                     'src/physics/scalar_assembly.hpp','src/physics/scalar_assembly.cpp',
                     'src/physics/scalar2d.cpp','src/physics/scalar_p2.cpp',
                     'include/eonsim/scalar_element.hpp','src/fem/scalar_element.cpp',
                     'include/eonsim/scalar_operators.hpp','src/physics/scalar_operators.cpp',
                     'cases/scalar2d/affine_diffusion.yaml','cmake/EONSimTests.cmake'):
            with self.subTest(path=path):
                self.assertTrue(required <= set(s.classify([path],POLICY)['tests']))
        self.assertEqual(s.classify(['tests/verify_scalar_affine_diffusion.py'],POLICY)['tests'],
                         ['scalar_affine_diffusion', 'scalar_affine_robin', 'scalar_cubic_data', 'scalar_cubic_data_restart', 'scalar_source_regions', 'scalar_source_regions_restart', 'scalar_time_reaction', 'scalar_time_reaction_restart', 'scalar_time_robin', 'scalar_time_robin_restart', 'scalar_time_series', 'scalar_time_series_restart'])
        self.assertEqual(s.classify(['tests/verify_scalar_affine_diffusion_restart.py'],POLICY)['tests'],
                         ['scalar_affine_diffusion_restart', 'scalar_affine_robin_restart', 'scalar_cubic_data_restart', 'scalar_time_robin_restart'])
        for path in ('tests/verify_scalar_affine_diffusion.py','tests/verify_scalar_affine_capacity.py',
                     'tests/verify_scalar_capacity.py','tests/verify_scalar_materials.py',
                     'tests/test_scalar_affine_diffusion_reference.py'):
            with self.subTest(path=path):
                self.assertIn('tests/test_scalar_affine_diffusion_reference.py',
                              s.classify([path],POLICY)['python'])
        for path in ('tests/verify_scalar_affine_reaction_restart.py',
                     'tests/verify_scalar_capacity_restart.py','tests/verify_scalar_reaction_restart.py',
                     'tests/verify_scalar_assembly_compatibility.py'):
            self.assertIn('scalar_affine_diffusion_restart',s.classify([path],POLICY)['tests'])

    def test_affine_robin_covers_trace_values_identity_and_reference(self):
        required={'scalar_affine_robin','scalar_affine_robin_restart'}
        for path in ('include/eonsim/config.hpp','src/core/config.cpp',
                     'include/eonsim/scalar_material.hpp',
                     'src/physics/scalar_material_plan.hpp','src/physics/scalar_material_plan.cpp',
                     'src/physics/scalar_assembly.hpp','src/physics/scalar_assembly.cpp',
                     'src/physics/scalar2d.cpp','src/physics/scalar_p2.cpp',
                     'include/eonsim/scalar_element.hpp','src/fem/scalar_element.cpp',
                     'include/eonsim/scalar_operators.hpp','src/physics/scalar_operators.cpp',
                     'cases/scalar2d/affine_robin.yaml','cmake/EONSimTests.cmake'):
            with self.subTest(path=path):
                self.assertTrue(required <= set(s.classify([path],POLICY)['tests']))
        self.assertEqual(s.classify(['tests/verify_scalar_affine_robin.py'],POLICY)['tests'],
                         ['scalar_affine_robin', 'scalar_cubic_data', 'scalar_cubic_data_restart', 'scalar_source_regions', 'scalar_time_robin', 'scalar_time_series', 'scalar_time_series_restart'])
        self.assertEqual(s.classify(['tests/verify_scalar_affine_robin_restart.py'],POLICY)['tests'],
                         ['scalar_affine_robin_restart', 'scalar_cubic_data_restart', 'scalar_time_robin_restart'])
        for path in ('tests/verify_scalar_affine_robin.py','tests/verify_scalar_affine_diffusion.py',
                     'tests/verify_scalar_affine_capacity.py','tests/verify_scalar_capacity.py',
                     'tests/verify_scalar_materials.py','tests/test_scalar_affine_robin_reference.py'):
            with self.subTest(path=path):
                self.assertIn('tests/test_scalar_affine_robin_reference.py',
                              s.classify([path],POLICY)['python'])
        for path in ('tests/verify_scalar_affine_diffusion_restart.py',
                     'tests/verify_scalar_affine_reaction_restart.py',
                     'tests/verify_scalar_capacity_restart.py','tests/verify_scalar_reaction_restart.py',
                     'tests/verify_scalar_assembly_compatibility.py'):
            self.assertIn('scalar_affine_robin_restart',s.classify([path],POLICY)['tests'])

    def test_cubic_data_covers_explicit_functions_time_and_identity(self):
        required={'scalar_cubic_data','scalar_cubic_data_restart'}
        for path in ('include/eonsim/config.hpp','src/core/config.cpp',
                     'src/physics/scalar2d.cpp','src/physics/scalar_p2.cpp',
                     'src/physics/scalar_assembly.hpp','src/physics/scalar_assembly.cpp',
                     'src/physics/scalar_material_plan.hpp','src/physics/scalar_material_plan.cpp',
                     'include/eonsim/time_integration.hpp','include/eonsim/time_step.hpp',
                     'include/eonsim/checkpoint.hpp','src/io/checkpoint.cpp',
                     'tests/verify_scalar_cubic_data.py','cases/scalar2d/cubic_data.yaml',
                     'cmake/EONSimTests.cmake'):
            with self.subTest(path=path):
                self.assertTrue(required <= set(s.classify([path],POLICY)['tests']))
        self.assertEqual(s.classify(['tests/verify_scalar_cubic_data_restart.py'],POLICY)['tests'],
                         ['scalar_cubic_data_restart'])
        self.assertEqual(s.classify(['tests/test_scalar_cubic_data_reference.py'],POLICY)['tests'],[])
        for path in ('tests/verify_scalar_cubic_data.py','tests/test_scalar_cubic_data_reference.py',
                     'tests/verify_scalar_affine_robin.py','tests/verify_scalar_capacity.py',
                     'tests/verify_scalar_materials.py'):
            with self.subTest(path=path):
                self.assertIn('tests/test_scalar_cubic_data_reference.py',
                              s.classify([path],POLICY)['python'])

    def test_source_regions_cover_cell_loads_stage_diagnostics_and_identity(self):
        required={'scalar_source_regions','scalar_source_regions_restart'}
        for path in ('include/eonsim/config.hpp','src/core/config.cpp',
                     'src/physics/scalar_material_plan.hpp','src/physics/scalar_material_plan.cpp',
                     'src/physics/scalar_assembly.hpp','src/physics/scalar_assembly.cpp',
                     'src/physics/scalar2d.cpp','src/physics/scalar_p2.cpp',
                     'include/eonsim/scalar_element.hpp','src/fem/scalar_element.cpp',
                     'include/eonsim/time_integration.hpp','include/eonsim/time_step.hpp',
                     'include/eonsim/checkpoint.hpp','src/io/checkpoint.cpp',
                     'cmake/EONSimTests.cmake'):
            with self.subTest(path=path):
                self.assertTrue(required <= set(s.classify([path],POLICY)['tests']))
        self.assertEqual(s.classify(['tests/verify_scalar_source_regions.py'],POLICY)['tests'],
                         ['scalar_source_regions', 'scalar_time_series', 'scalar_time_series_restart'])
        example_tests=s.classify(['cases/scalar2d/regional_source.yaml'],POLICY)['tests']
        self.assertIn('scalar_source_regions',example_tests)
        self.assertNotIn('scalar_source_regions_restart',example_tests)
        self.assertEqual(s.classify(['tests/verify_scalar_source_regions_restart.py'],POLICY)['tests'],
                         ['scalar_source_regions_restart'])
        self.assertEqual(s.classify(['tests/test_scalar_source_regions_reference.py'],POLICY)['tests'],[])
        for path in ('tests/verify_scalar_source_regions.py','tests/test_scalar_source_regions_reference.py',
                     'tests/verify_scalar_cubic_data.py','tests/verify_scalar_affine_robin.py',
                     'tests/verify_scalar_affine_diffusion.py','tests/verify_scalar_affine_capacity.py',
                     'tests/verify_scalar_capacity.py','tests/verify_scalar_materials.py'):
            with self.subTest(path=path):
                self.assertIn('tests/test_scalar_source_regions_reference.py',
                              s.classify([path],POLICY)['python'])

    def test_time_series_cover_events_loads_and_restart_identity(self):
        required={'scalar_time_series','scalar_time_series_restart'}
        for path in ('include/eonsim/config.hpp','src/core/config.cpp',
                     'src/physics/scalar2d.cpp','src/physics/scalar_p2.cpp',
                     'src/physics/scalar_assembly.hpp','src/physics/scalar_assembly.cpp',
                     'include/eonsim/time_integration.hpp','include/eonsim/time_step.hpp',
                     'include/eonsim/checkpoint.hpp','src/io/checkpoint.cpp',
                     'cmake/EONSimTests.cmake'):
            with self.subTest(path=path):
                self.assertTrue(required <= set(s.classify([path],POLICY)['tests']))
        self.assertEqual(s.classify(['tests/verify_scalar_time_series_restart.py'],POLICY)['tests'],
                         ['scalar_time_reaction_restart', 'scalar_time_robin_restart', 'scalar_time_series_restart'])
        self.assertEqual(s.classify(['tests/verify_scalar_time_series.cpp'],POLICY)['tests'],
                         ['scalar_time_series_oracles'])
        self.assertIn('scalar_time_series_oracles',s.classify(['include/eonsim/config.hpp'],POLICY)['tests'])
        for path in ('tests/verify_scalar_time_series.py','tests/test_scalar_time_series_reference.py',
                     'tests/test_scalar_source_regions_reference.py',
                     'cases/scalar2d/time_series.yaml'):
            with self.subTest(path=path):
                self.assertIn('tests/test_scalar_time_series_reference.py',s.classify([path],POLICY)['python'])
        self.assertNotIn('fsi_tube',s.classify(['tests/verify_scalar_time_series.py'],POLICY)['tests'])

    def test_time_reaction_stage_operator_and_shared_interpolation_consumers(self):
        required={'scalar_time_reaction','scalar_time_reaction_restart'}
        for path in ('include/eonsim/config.hpp','include/eonsim/scalar_material.hpp',
                     'include/eonsim/scalar_time_series.hpp','src/core/config.cpp',
                     'src/physics/scalar2d.cpp','src/physics/scalar_p2.cpp',
                     'src/physics/scalar_assembly.hpp','src/physics/scalar_assembly.cpp',
                     'src/physics/scalar_material_plan.hpp','src/physics/scalar_material_plan.cpp',
                     'include/eonsim/time_integration.hpp','include/eonsim/time_step.hpp',
                     'include/eonsim/checkpoint.hpp','src/io/checkpoint.cpp','cmake/EONSimTests.cmake'):
            with self.subTest(path=path):
                self.assertTrue(required <= set(s.classify([path],POLICY)['tests']))
        # The extracted interpolation is used by both configuration data and
        # reaction material values; retain both pre-existing consumer sets.
        existing=s.classify(['include/eonsim/config.hpp','include/eonsim/scalar_material.hpp'],POLICY)
        shared=s.classify(['include/eonsim/scalar_time_series.hpp'],POLICY)
        self.assertEqual(set(shared['tests']),set(existing['tests'])-{'topopt_verification','stokes2d_verification','stokes2d_layout','scalar3d_verification','scalar_hex_verification','reference_interface','nonmatching_output','meshopt_fsi_tensor','meshopt_fsi_nonlinear','thermoelastic_config','thermoelastic_element','thermoelastic_verification','heat_mass3d_verification'})
        self.assertIn('scalar_time_series_oracles',shared['tests'])
        self.assertEqual(s.classify(['tests/verify_scalar_time_reaction.py'],POLICY)['tests'],
                         ['scalar_time_reaction', 'scalar_time_robin'])
        self.assertEqual(s.classify(['tests/verify_scalar_time_reaction_restart.py'],POLICY)['tests'],
                         ['scalar_time_reaction_restart', 'scalar_time_robin_restart'])
        for path in ('tests/verify_scalar_time_series.py','tests/verify_scalar_time_reaction.py',
                     'tests/test_scalar_source_regions_reference.py',
                     'tests/test_scalar_time_reaction_reference.py'):
            with self.subTest(path=path):
                self.assertIn('tests/test_scalar_time_reaction_reference.py',
                              s.classify([path],POLICY)['python'])
        self.assertIn('scalar_time_reaction',
                      s.classify(['cases/scalar2d/time_reaction.yaml'],POLICY)['tests'])

    def test_time_robin_stage_restart_and_reference_consumers(self):
        required={'scalar_time_robin','scalar_time_robin_restart'}
        for path in ('include/eonsim/config.hpp','include/eonsim/scalar_material.hpp',
                     'include/eonsim/scalar_time_series.hpp','src/core/config.cpp',
                     'src/physics/scalar2d.cpp','src/physics/scalar_p2.cpp',
                     'src/physics/scalar_assembly.hpp','src/physics/scalar_assembly.cpp',
                     'src/physics/scalar_material_plan.hpp','src/physics/scalar_material_plan.cpp',
                     'include/eonsim/time_integration.hpp','include/eonsim/time_step.hpp',
                     'include/eonsim/checkpoint.hpp','src/io/checkpoint.cpp','cmake/EONSimTests.cmake'):
            with self.subTest(path=path):
                self.assertTrue(required <= set(s.classify([path],POLICY)['tests']))
        self.assertEqual(s.classify(['tests/verify_scalar_time_robin.py'],POLICY)['tests'],
                         ['scalar_time_robin'])
        self.assertEqual(s.classify(['tests/verify_scalar_time_robin_restart.py'],POLICY)['tests'],
                         ['scalar_time_robin_restart'])
        self.assertEqual(s.classify(['tests/test_scalar_time_robin_reference.py'],POLICY)['tests'],[])
        for path in ('tests/verify_scalar_time_robin.py','tests/test_scalar_time_robin_reference.py',
                     'tests/verify_scalar_time_reaction.py','tests/verify_scalar_time_series.py',
                     'tests/verify_scalar_affine_robin.py'):
            with self.subTest(path=path):
                selected=s.classify([path],POLICY)
                self.assertIn('tests/test_scalar_time_robin_reference.py',selected['python'])
        for path in ('tests/verify_scalar_time_reaction_restart.py',
                     'tests/verify_scalar_time_series_restart.py',
                     'tests/verify_scalar_affine_robin_restart.py',
                     'tests/verify_scalar_affine_diffusion_restart.py'):
            with self.subTest(path=path):
                self.assertIn('scalar_time_robin_restart',s.classify([path],POLICY)['tests'])
        self.assertNotIn('scalar_time_robin_restart',
                         s.classify(['tests/verify_scalar_time_reaction.py'],POLICY)['tests'])
        self.assertIn('scalar_time_robin',s.classify(['cases/scalar2d/time_robin.yaml'],POLICY)['tests'])

    def test_unknown_never_falls_back_to_all(self):
        for path in ('src/physics/new_model.cpp','tests/verify_new.py','scripts/cloud/new_runner.py',
                     'benchmarks/solvers/new_benchmark.py','research/experiments/new_study.py'):
            with self.subTest(path=path), self.assertRaisesRegex(ValueError,'Missing CI mapping'):
                s.classify([path],POLICY)

    def test_existing_production_paths_have_mappings(self):
        paths=subprocess.check_output(['git','ls-files','src','include','cases','cmake','scripts','tests','benchmarks','research','environments','.github'],cwd=ROOT,text=True).splitlines()
        s.classify(paths,POLICY)

    def test_extracted_modules_keep_their_original_coverage(self):
        owners={
            'src/algebra/nonlinear': 'src/algebra/nonlinear_system.cpp',
            'src/algebra/linear': 'src/algebra/nonlinear_system.cpp',
            'src/algebra/preconditioner': 'src/algebra/nonlinear_system.cpp',
            'src/algebra/multigrid': 'src/algebra/monolithic_fsi_mg.cpp',
            'src/physics/fsi': 'src/physics/fsi.cpp',
        }
        pairs=[(path.relative_to(ROOT).as_posix(),owner)
               for directory,owner in owners.items()
               for path in sorted((ROOT/directory).iterdir()) if path.is_file()]
        pairs += [('src/core/petsc_runtime.cpp','src/algebra/linear_system.cpp'),
                  ('cmake/EONSimModules.cmake','CMakeLists.txt')]
        for path,owner in pairs:
            with self.subTest(path=path):
                actual=s.classify([path],POLICY)
                expected=s.classify([owner],POLICY)
                for kind in ('tests','python'):
                    self.assertEqual(actual[kind],expected[kind])

    def test_meshopt_contract_coverage(self):
        for path in ('src/physics/fsi.cpp','src/physics/fsi/assembly.cpp',
                     'src/physics/fsi/assembly_workspace.cpp','src/physics/fsi/state.hpp',
                     'src/core/config.cpp','include/eonsim/meshopt_kernels.hpp',
                     'cases/fsi/generate_domains.py','cases/poisson/generate_mesh.py'):
            with self.subTest(path=path):
                self.assertIn('meshopt_fsi_tensor',s.classify([path],POLICY)['tests'])
        self.assertNotIn('meshopt_fsi_tensor',
                         s.classify(['include/eonsim/scalar_time_series.hpp'],POLICY)['tests'])
        self.assertEqual(s.targets_for(['meshopt_tet4_cli'],POLICY['tests']),
                         ['eonsim-meshopt'])
        self.assertIn('meshopt_curved_hex',
                      s.classify(['src/meshopt/hex_kernels.cpp'],POLICY)['tests'])

    def test_mopt_integrated_workflow_contracts(self):
        contracts = {
            "mopt-hex-transport-contract.yml": {"meshopt_curved_hex", "meshopt_hex_transport"},
            "mopt-hex-mpi-contract.yml": {"meshopt_curved_hex_mpi2"},
            "mopt-hex-cli-mpi-contract.yml": {"meshopt_hex_transport_mpi2"},
            "mopt-cell-metric-contract.yml": {"meshopt_cell_metric"},
            "mopt-elliptic-contract.yml": {"meshopt_elliptic_tensor"},
            "mopt-ale-contract.yml": {"meshopt_nonlinear_ale_mpi1", "meshopt_nonlinear_ale_mpi2"},
            "mopt-ale-quality-gcl-contract.yml": {"meshopt_fsi_nonlinear"},
        }
        for workflow, required in contracts.items():
            with self.subTest(workflow=workflow):
                path = ".github/workflows/" + workflow
                self.assertTrue((ROOT/path).is_file())
                self.assertTrue(required <= set(s.classify([path], POLICY)["tests"]))

    def test_script_relocations_keep_checks_and_add_entrypoint_regressions(self):
        manifest=json.loads((ROOT/'research/entrypoints.json').read_text())
        for entry in manifest['relocations']+manifest['additional_aliases']:
            with self.subTest(path=entry['canonical']):
                legacy=s.classify([entry['legacy']],POLICY)
                canonical=s.classify([entry['canonical']],POLICY)
                for kind in ('tests','python'):
                    self.assertEqual(legacy[kind],canonical[kind])
                self.assertTrue({'tests/test_script_entrypoints.py',
                                 'tests/test_benchmark_layout.py'} <= set(canonical['python']))
        got=s.classify(['research/entrypoints.json'],POLICY)
        self.assertEqual(got['tests'],[])
        self.assertEqual(got['python'],['tests/test_benchmark_layout.py','tests/test_script_entrypoints.py'])

    def test_vem_selects_kernel_and_polygon_solver(self):
        for path in ('src/fem/vem.cpp', 'src/mesh/vem_mesh.cpp', 'cases/vem/poisson.yaml',
                     'apps/vem_main.cpp', 'src/core/vem_config.cpp', 'tests/verify_vem.py'):
            selected = s.classify([path], POLICY)['tests']
            self.assertTrue({'vem_element', 'vem_polygon'} <= set(selected))
            self.assertTrue({'eonsim-vem', 'verify_vem_element'} <=
                            set(s.targets_for(selected, POLICY['tests'])))

    def test_valve_source_selection(self):
        names = {f'verify_valve_{part}' for part in
                 ('shell', 'contact', 'immersed', 'seal', 'dry', 'coupled')}
        for path in ('include/eonsim/valve/types.hpp', 'src/physics/valve/shell.cpp',
                     'tests/valve/immersed.cpp', 'apps/valve_main.cpp', 'cmake/EONSimValve.cmake'):
            with self.subTest(path=path):
                self.assertTrue(names <= set(s.classify([path], POLICY)['tests']))
        self.assertEqual(set(s.targets_for(sorted(names), POLICY['tests'])), names | {'eonsim_valve'})
        self.assertIn('eonsim_valve', POLICY['tests']['verify_valve_coupled']['targets'])
        for name in names:
            self.assertEqual(POLICY['tests'][name]['ranks'], [1])

    def test_valve_distributed_source_selection(self):
        names = {f'verify_valve_distributed_mpi{rank}': rank for rank in (1, 2, 4)}
        for path in ('include/eonsim/valve/solve.hpp', 'src/physics/valve/partition.hpp',
                     'src/physics/valve/solve.cpp', 'tests/valve/distributed.cpp',
                     'apps/valve_main.cpp', 'cmake/EONSimValve.cmake'):
            with self.subTest(path=path):
                checks = s.classify([path], POLICY)['tests']
                self.assertTrue(set(names) <= set(checks))
                targets = s.targets_for(checks, POLICY['tests'])
                self.assertTrue({'eonsim_valve', 'verify_valve_distributed'} <= set(targets))
        for name, rank in names.items():
            self.assertEqual(POLICY['tests'][name]['ranks'], [rank])
            self.assertEqual(s.targets_for([name], POLICY['tests']), ['verify_valve_distributed'])

    def test_declared_targets_and_ranks(self):
        self.assertEqual(s.targets_for(['poisson_verification'],POLICY['tests']),['eonsim'])
        self.assertEqual(s.targets_for(['pc_plan_mpi1','pc_plan_mpi2'],POLICY['tests']),['verify_pc_plan'])
        for entry in POLICY['tests'].values():
            self.assertTrue(entry['ranks'])
            self.assertTrue(set(entry['ranks']) <= {1,2,4})
            for target in entry['targets']:
                # Explicit paths for applications and verification targets
                # in subdirectories. Every selected source must exist.
                applications = {'eonsim': 'src/main.cpp',
                                'eonsim-vem': 'apps/vem_main.cpp',
                                'eonsim-meshopt': 'apps/meshopt_main.cpp',
                                'eonsim-meshopt-hex': 'apps/meshopt_hex_main.cpp',
                                'eonsim-meshopt-mixed': 'apps/meshopt_mixed_main.cpp',
                                'eonsim-vem-flow3d': 'apps/vem_flow3d_main.cpp',
                                'eonsim-vem3d': 'apps/vem3d_main.cpp',
                                'eonsim-meshopt-kkt': 'apps/meshopt_kkt_main.cpp',
                                'eonsim_valve': 'apps/valve_main.cpp',
                                'verify_valve_shell': 'tests/valve/shell.cpp',
                                'verify_valve_contact': 'tests/valve/contact.cpp',
                                'verify_valve_immersed': 'tests/valve/immersed.cpp',
                                'verify_valve_seal': 'tests/valve/seal.cpp',
                                'verify_valve_dry': 'tests/valve/dry.cpp',
                                'verify_valve_coupled': 'tests/valve/coupled.cpp',
                                'verify_valve_distributed': 'tests/valve/distributed.cpp'}
                source = applications.get(target, f'tests/{target}.cpp')
                self.assertTrue((ROOT/source).is_file(), target)

    def test_exact_names_reject_empty_duplicate_and_unknown(self):
        for names in ([], ['poisson_verification']*2, ['poisson.*'], 'poisson_verification'):
            with self.subTest(names=names), self.assertRaises(ValueError):
                s.checked_names(names,POLICY['tests'])
        self.assertEqual(s.test_filter(['a','b']),['-R','^(a|b)$'])

    def test_vem_flow3d(self):
        for path in ('src/fem/vem_flow3d_reconstruction.cpp', 'tests/verify_vem_flow3d_robust.cpp',
                     'tests/verify_vem_flow3d_rotation_ale.cpp',
                     'src/physics/vem_flow3d_transient2.cpp', 'include/eonsim/vem_flow3d_transient2.hpp',
                     'tests/verify_vem_flow3d_transient2.cpp', 'tests/verify_vem_flow3d_vessel2.cpp',
                     'tests/verify_vem_flow3d_ns2.cpp',
                     'tests/verify_vem_flow3d_bdf2.cpp', 'include/eonsim/vem_flow3d_time.hpp',
                     'tests/verify_vem_flow3d_transport2.cpp', 'src/fem/vem_flow3d_transport2.cpp',
                     'tests/verify_vem_flow3d_ale2.cpp', 'src/fem/vem_flow3d_ale2.cpp',
                     'tests/verify_vem_flow3d_stokes2.cpp',
                     'tests/verify_vem_flow3d_vessel_fsi.cpp',
                     'tests/verify_vem_flow3d_vessel.cpp',
                     'tests/verify_vem_flow3d_quadratic.cpp', 'src/fem/vem_flow3d_quadratic.cpp',
                     'tests/verify_vem_flow3d_matrix_free.cpp',
                     'src/fem/vem_flow3d_element.cpp', 'src/physics/vem_flow3d.cpp',
                     'src/physics/vem_flow3d_wall.cpp', 'src/algebra/vem_flow3d_mpi.cpp',
                     'src/algebra/vem_flow3d_petsc.cpp', 'apps/vem_flow3d_main.cpp',
                     'cmake/EONSimVemFlow3DTests.cmake', 'tests/verify_vem_flow3d.py'):
            selected = s.classify([path], POLICY)['tests']
            self.assertTrue({'vem_flow3d_cli', 'vem_flow3d_element', 'vem_flow3d_wall',
                             'vem_flow3d_mpi1', 'vem_flow3d_mpi2', 'vem_flow3d_mpi4',
                             'vem_flow3d_reconstruction', 'vem_flow3d_robust_mpi2',
                             'vem_flow3d_rotation_ale_mpi2', 'vem_flow3d_bdf2_mpi2',
                             'vem_flow3d_transient2_mpi2', 'vem_flow3d_vessel2_mpi2', 'vem_flow3d_ns2_mpi2',
                             'vem_flow3d_transport2', 'vem_flow3d_ale2',
                             'vem_flow3d_stokes2_mpi2',
                             'vem_flow3d_vessel_fsi_mpi2',
                             'vem_flow3d_vessel',
                             'vem_flow3d_quadratic',
                             'vem_flow3d_matrix_free_mpi2',
                             'vem_flow3d_coupled_mpi2', 'vem_flow3d_petsc_mpi2'} <= set(selected))
            self.assertIn('eonsim-vem-flow3d', s.targets_for(selected, POLICY['tests']))

    def test_vem3d_solid(self):
        for path in ('src/mesh/vem3d_partition.cpp', 'src/physics/vem3d.cpp',
                     'apps/vem3d_main.cpp', 'cases/vem3d/impact.yaml'):
            self.assertIn('vem3d_solid', s.classify([path], POLICY)['tests'])
        self.assertEqual(set(s.classify(['src/physics/vem3d_element.cpp'], POLICY)['tests']),
                         {'vem3d_element', 'vem3d_solid', 'vem3d_contact', 'vem3d_interfaces', 'vem3d_scaling'})
        for path in ('src/physics/vem3d_contact.cpp', 'include/eonsim/vem3d_contact.hpp'):
            self.assertTrue({'vem3d_contact', 'vem3d_interfaces', 'vem3d_scaling'} <= set(s.classify([path], POLICY)['tests']))
        self.assertIn('vem3d_scaling', s.classify(['benchmarks/vem3d/scaling.py'], POLICY)['tests'])

    def test_inventory_drift_and_missing_selected_name(self):
        catalog={'a':{},'b':{}}
        self.assertEqual(s.validate_inventory([dict(name='a'),dict(name='b')],catalog,['b']),[dict(name='b')])
        for inventory in ([dict(name='a')], [dict(name='a'),dict(name='a')], [dict(name='a'),dict(name='c')]):
            with self.assertRaises(ValueError):s.validate_inventory(inventory,catalog,['a'])
        with self.assertRaises(ValueError):s.validate_inventory([dict(name='a'),dict(name='b')],catalog,['c'])

    def test_docs_followup_reuses_prior_coverage(self):
        plan=s.make_plan(CONTEXT,POLICY,['scripts/cloud/validate.py','README.md'],['README.md'],receipt())
        self.assertEqual(plan['tests'],[])
        self.assertEqual(plan['reused'],['poisson_verification'])
        self.assertEqual(plan['python'],[])
        self.assertEqual(plan['disposition'],'reused')

    def test_volume_shapes_cover_each_equation(self):
        required={f'generic_{name}_verification' for name in ('fluid','solid','ale','poisson')}
        for path in ('include/eonsim/volume_fe.hpp','include/eonsim/mechanics_cells.hpp',
                     'cases/mechanics/generate.py'):
            with self.subTest(path=path):
                self.assertTrue(required.issubset(s.classify([path],POLICY)['tests']))

    def test_changed_relevant_code_is_retested(self):
        plan=s.make_plan(CONTEXT,POLICY,['src/physics/poisson.cpp'],['src/physics/poisson.cpp'],receipt())
        self.assertEqual(plan['tests'],['case_schema','generic_poisson_verification','poisson_parallel','poisson_verification'])
        self.assertEqual(plan['reused'],[])

    def test_new_coverage_and_reverted_paths(self):
        plan=s.make_plan(CONTEXT,POLICY,['src/physics/poisson.cpp'],['README.md'],receipt())
        self.assertEqual(plan['tests'],['case_schema','generic_poisson_verification','poisson_parallel'])
        self.assertEqual(plan['reused'],['poisson_verification'])
        # Reverting an earlier source edit can still affect an executed path.
        plan=s.make_plan(CONTEXT,POLICY,['README.md'],['src/physics/poisson.cpp'],receipt())
        self.assertEqual(plan['tests'],['case_schema','generic_poisson_verification','poisson_parallel','poisson_verification'])

    def test_no_receipt_selects_pr_subset_not_all(self):
        plan=s.make_plan(CONTEXT,POLICY,['scripts/cloud/validate.py'])
        self.assertEqual(plan['tests'],['poisson_verification'])
        self.assertEqual(plan['reused'],[])

    def test_manual_all_and_explicit_cli_only_plan_requested_names(self):
        for kind, names in (('all', sorted(POLICY['tests'])), ('explicit', ['poisson_verification'])):
            with self.subTest(kind=kind), tempfile.TemporaryDirectory() as tmp:
                output=Path(tmp)/'plan.json'
                args=['selection.py','--selection',kind,'--tests','poisson_verification','--output',str(output),'--offline']
                with patch.dict(os.environ,{},clear=True),patch.object(sys,'argv',args),patch.object(s,'git',return_value='a'*40),patch.object(s,'fingerprint',return_value='policy'),patch.object(s.subprocess,'run') as checks,contextlib.redirect_stdout(io.StringIO()):
                    s.main()
                plan=json.loads(output.read_text())
                self.assertEqual(plan['tests'],names)
                self.assertEqual(plan['requested'],kind)
                self.assertEqual(checks.call_count,2)
                self.assertTrue(all(call.args[0][0]==sys.executable for call in checks.call_args_list))

    def test_pr_cannot_request_manual_full_suite(self):
        with tempfile.TemporaryDirectory() as tmp:
            event=Path(tmp)/'event.json';event.write_text(json.dumps(dict(pull_request={'base':{'sha':'a'*40},'head':{'sha':'b'*40}},number=1)))
            args=['selection.py','--selection','all','--output',str(Path(tmp)/'plan.json')]
            with patch.dict(os.environ,{'GITHUB_EVENT_PATH':str(event)},clear=True),patch.object(sys,'argv',args):
                with self.assertRaisesRegex(ValueError,'PRs only permit incremental'):s.main()

    def test_rename_classifies_deleted_and_added_paths(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            def git(*args):return subprocess.check_output(['git',*args],cwd=root,text=True).strip()
            git('init','-q');git('config','user.name','CI');git('config','user.email','ci@example.invalid')
            (root/'old.cpp').write_text('unchanged\n');git('add','.');git('commit','-qm','before')
            before=git('rev-parse','HEAD')
            (root/'old.cpp').rename(root/'new.cpp');git('add','-A');git('commit','-qm','after')
            self.assertEqual(set(s.changed_paths(before,'HEAD',root)),{'old.cpp','new.cpp'})


class ReceiptTests(unittest.TestCase):
    def test_matching_receipt_is_reusable(self):
        self.assertTrue(s.reusable(receipt(),CONTEXT,POLICY['tests'],lambda *_:True))

    def test_receipt_mismatch_or_incomplete_evidence_is_not_reusable(self):
        mutations=[('base','e'*40),('pr',2),('repository','other/repo'),('fingerprint','old'),
                   ('status','failed'),('status','cancelled'),('schema',0),('head','bad'),
                   ('covered',['not-a-test']),('covered',['poisson_verification']*2),('origins',{})]
        for key,value in mutations:
            old=receipt();old[key]=value
            with self.subTest(key=key,value=value):
                self.assertFalse(s.reusable(old,CONTEXT,POLICY['tests'],lambda *_:True))
        self.assertFalse(s.reusable(receipt(),CONTEXT,POLICY['tests'],lambda *_:False))
        old=receipt();del old['origins']['poisson_verification']['release']
        self.assertFalse(s.reusable(old,CONTEXT,POLICY['tests'],lambda *_:True))
        old=receipt();old['origins']['poisson_verification']['debug']={'run_id':10,'commit':'c'*40}
        self.assertFalse(s.reusable(old,CONTEXT,POLICY['tests'],lambda *_:True))

    def test_finish_requires_release_only_and_exact_results(self):
        plan=s.make_plan(CONTEXT,POLICY,['scripts/cloud/validate.py'])
        result=r.finish(plan,{'release':summary('release')},POLICY['tests'],'lock')
        self.assertEqual(result['executed'],['poisson_verification'])
        self.assertEqual(result['origins']['poisson_verification']['release']['run_id'],20)
        for modes in ({}, {'debug':summary('debug')},
                      {'release':summary('release'), 'debug':summary('debug')}):
            with self.assertRaises(ValueError):r.finish(plan,modes,POLICY['tests'],'lock')
        for field,value in [('status','failed'),('commit','f'*40),('dirty',True),('mode','wrong'),
                            ('petsc','3.19.6'),('lock_sha256','other'),('tests',[]),
                            ('tests',summary('release')['tests']*2)]:
            modes={'release':summary('release')};modes['release'][field]=value
            with self.subTest(field=field),self.assertRaises(ValueError):
                r.finish(plan,modes,POLICY['tests'],'lock')
        for field,value in [('status','skipped'),('status','failed'),('exit_code',1),('timeout',True)]:
            modes={'release':summary('release')};modes['release']['tests'][0][field]=value
            with self.assertRaises(ValueError):r.finish(plan,modes,POLICY['tests'],'lock')

    def test_reuse_preserves_original_provenance(self):
        plan=s.make_plan(CONTEXT,POLICY,['scripts/cloud/validate.py'],['README.md'],receipt())
        result=r.finish(plan,{},POLICY['tests'],'lock')
        self.assertEqual(result['executed'],[])
        self.assertEqual(result['origins'],receipt()['origins'])
        self.assertEqual(result['disposition'],'reused')
        with self.assertRaises(ValueError):r.finish(plan,{'debug':summary('debug')},POLICY['tests'],'lock')

    def test_doc_only_receipt_does_not_claim_numerical_pass(self):
        result=r.finish(s.make_plan(CONTEXT,POLICY,['README.md']),{},POLICY['tests'],'lock')
        self.assertEqual(result['covered'],[])
        self.assertEqual(result['disposition'],'not_required')

    def test_archive_is_read_without_extracting_paths(self):
        def archive(name):
            stream=io.BytesIO()
            with zipfile.ZipFile(stream,'w') as z:z.writestr(name,json.dumps(receipt()))
            return stream.getvalue()
        self.assertEqual(r.read_archive(archive('receipt.json')),receipt())
        with self.assertRaises(ValueError):r.read_archive(archive('../receipt.json'))

    def test_cross_host_redirect_drops_token(self):
        req=urllib.request.Request('https://api.github.com/source',headers={'Authorization':'Bearer secret'})
        redirected=r.SafeRedirect().redirect_request(req,None,302,'',{},'https://storage.example/artifact')
        self.assertIsNone(redirected.get_header('Authorization'))

    def test_missing_or_expired_artifacts_do_not_reuse(self):
        run=dict(id=10,conclusion='success',pull_requests=[dict(number=1)],head_sha='b'*40)
        for artifacts in ([],[dict(name='incremental-receipt',expired=True,id=1)]):
            with patch.dict(os.environ,GH_TOKEN='fake'),patch.object(r,'api',side_effect=[{'workflow_runs':[run]},{'artifacts':artifacts}]):
                self.assertIsNone(r.find_previous(CONTEXT,POLICY['tests']))

    def test_successful_run_and_receipt_identity_are_checked(self):
        run=dict(id=10,conclusion='success',pull_requests=[dict(number=1)],head_sha='b'*40)
        artifact=dict(name='incremental-receipt',expired=False,id=1)
        for number in (10,11):
            prior=receipt();prior['run_id']=number
            with patch.dict(os.environ,GH_TOKEN='fake'),patch.object(r,'api',side_effect=[{'workflow_runs':[run]},{'artifacts':[artifact]},b'data']),patch.object(r,'read_archive',return_value=prior),patch.object(r.subprocess,'run') as ancestry:
                ancestry.return_value.returncode=0
                result=r.find_previous(CONTEXT,POLICY['tests'])
                self.assertEqual(result is not None,number==10)


if __name__=='__main__':
    unittest.main()
