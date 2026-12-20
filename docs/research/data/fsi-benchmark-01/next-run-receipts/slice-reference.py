import sys
import numpy as np
source,target = sys.argv[1:]
with np.load(source, allow_pickle=False) as data:
    result = {key: data[key][:8] if key == 'times' or key.startswith('field_') else data[key] for key in data.files}
    np.savez(target, **result)
