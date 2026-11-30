"""Focused negative guards for the C20 manifest, runnable without PETSc or Slurm."""
from pathlib import Path
import json
import tempfile
import unittest

from formal_manifest import digest, partition, pinned, window, verify_direct_memory_receipt, verify_full_node


class ManifestGuards(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)

    def test_binary_identity(self):
        path = self.root / 'binary'
        path.write_bytes(b'first')
        spec = dict(path=str(path), sha256=digest(path))
        self.assertTrue(pinned(spec).samefile(path))
        path.write_bytes(b'second')
        with self.assertRaisesRegex(ValueError, 'Identity differs'):
            pinned(spec)

    def test_missing_reference(self):
        with self.assertRaises(FileNotFoundError):
            pinned(dict(path=str(self.root/'window.json'), sha256='0'*64))

    def test_changed_partition_under_same_name(self):
        file = self.root / 'rank_0.h5'
        file.write_bytes(b'original')
        index = {file.name:digest(file)}
        partition(self.root, index)
        file.write_bytes(b'reordered')
        with self.assertRaisesRegex(ValueError, 'Changed partition shard'):
            partition(self.root, index)

    def test_failed_window(self):
        row = dict(case='C',steps=20,accepted_steps=list(range(1,21)),exit_code=1)
        (self.root/'window.json').write_text(json.dumps(row))
        with self.assertRaisesRegex(ValueError, 'Ineligible window'):
            window(self.root,'binary','source')

    def test_direct_reference_memory(self):
        budget,reserve=140*2**30,32*2**30
        row=dict(rss_limit=budget)
        with self.assertRaisesRegex(ValueError,'memory preflight'):
            verify_direct_memory_receipt(row)
        row['memory_preflight']=dict(process_tree_budget=budget,reserved_bytes=reserve,
            host=dict(MemAvailable=budget+reserve),cgroups=[dict(path='/sys/fs/cgroup/memory/job',limit=None,usage=100),
                dict(path='/sys/fs/cgroup/memory',limit=budget+reserve+10,usage=10)])
        verify_direct_memory_receipt(row)
        row['memory_preflight']['cgroups'][1]['usage']+=1
        with self.assertRaisesRegex(ValueError,'memory preflight'):
            verify_direct_memory_receipt(row)

    def test_old_slurm_full_node(self):
        j='JobId=10 JobState=RUNNING OverSubscribe=NO NumCPUs=128 NumNodes=1 Partition=p NodeList=host TRES=cpu=128,node=1'
        p='PartitionName=p OverSubscribe=NO'
        n='NodeName=host CPUAlloc=128 CPUTot=128'
        queue='10|RUNNING|host'
        verify_full_node('10',j,p,n,queue,'none')
        for args in [(j,p,n,queue+'\n11|RUNNING|host','none'),(j,p,n,queue,'jobs'),
                     (j,p,n.replace('CPUAlloc=128','CPUAlloc=64'),queue,'none'),
                     (j,p.replace('=NO','=YES'),n,queue,'none'),(j.replace('cpu=128','cpu=64'),p,n,queue,'none')]:
            with self.assertRaises(ValueError):
                verify_full_node('10',*args)

    def test_unqualified_lu(self):
        log = self.root / 'solve.log'
        log.write_text('exit 0')
        row = dict(case='C',steps=20,accepted_steps=list(range(1,21)),exit_code=0,
                   compiled_source='source',binary='binary',log_sha256=digest(log),
                   profile='lu',qualification='failed')
        (self.root/'window.json').write_text(json.dumps(row))
        with self.assertRaisesRegex(ValueError,'Missing independent qualification'):
            window(self.root,'binary','source',lu=True)


if __name__ == '__main__':
    unittest.main()
