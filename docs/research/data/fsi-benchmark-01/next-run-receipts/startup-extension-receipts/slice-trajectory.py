import sys
import numpy as np
source, output, start, stride, count = sys.argv[1:]
start, stride, count = map(int, (start, stride, count))
rows = start - 1 + np.arange(count) * stride
with np.load(source, allow_pickle=False) as data:
    np.savez(output, **{key: data[key][rows] if key == 'times' or key.startswith('field_') else data[key] for key in data.files})
