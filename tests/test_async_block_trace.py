import unittest
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from scripts.workflow.block_trace import summarize


class BlockTrace(unittest.TestCase):
    def test_nested_rank_local(self):
        lines = []
        for rank, child in enumerate((7, 3, 4)):
            start = f"block_trace rank={rank} attempt=1 correction=1 prefix=- calls=1 its=1 "
            lines.append(start + f"object=1 role=KSPSolve inclusive=10 self={10-child}")
            lines.append(start + f"object=2 role=PCApply inclusive={child} self={child}")
        root, pc = summarize(lines, 3)
        self.assertEqual(root["self"]["median"], 6)
        self.assertEqual(pc["inclusive"]["max"], 7)
        for bad in (lines[:-1], lines+lines, lines+["block_trace_invalid"], lines[2:],
                    [lines[0].replace("self=3", "self=nan"), *lines[1:]]):
            with self.assertRaises(ValueError):
                summarize(bad, 3)


if __name__ == "__main__":
    unittest.main()
