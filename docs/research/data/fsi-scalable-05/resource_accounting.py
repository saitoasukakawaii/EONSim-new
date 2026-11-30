"""Single-node solver-window allocation and active-rank accounting."""
import math
from pathlib import Path, PurePosixPath
import re


def direct_memory_budget(limit):
    """Check the exclusive reference job against actual RAM and ancestor cgroup limits."""
    reserve = 32 * 2**30
    meminfo = Path('/proc/meminfo').read_text()
    host = {k: int(v)*1024 for k,v in re.findall(r'^(MemTotal|MemAvailable):\s+(\d+) kB$',meminfo,re.M)}
    if host['MemAvailable'] < limit + reserve:
        raise ValueError('Insufficient available RAM for the declared direct reference and node reserve')
    entries=[line.split(':',2) for line in Path('/proc/self/cgroup').read_text().splitlines()]
    selected=next(((1,relative) for _,controllers,relative in entries if 'memory' in controllers.split(',')),None)
    if selected is None:
        selected=next(((2,relative) for hierarchy,controllers,relative in entries if hierarchy=='0' and not controllers),None)
    if selected is None:
        raise ValueError('No process memory cgroup')
    version,relative=selected
    path=Path(relative)
    if not path.is_absolute() or '..' in path.parts:
        raise ValueError('Unresolved process cgroup')
    mounts=[]
    for line in Path('/proc/self/mountinfo').read_text().splitlines():
        info,fs=line.split(' - ',1)
        left,right=info.split(),fs.split()
        if (version==2 and right[0]=='cgroup2') or (version==1 and right[0]=='cgroup' and 'memory' in right[2].split(',')):
            def decode(v):
                return Path(re.sub(r'\\([0-7]{3})',lambda m:chr(int(m.group(1),8)),v))
            origin,mount=decode(left[3]),decode(left[4])
            if origin==Path('/') and path.is_relative_to(origin):
                mounts.append((origin,mount))
    if not mounts:
        raise ValueError('No visible root of the full memory cgroup hierarchy')
    origin,root=mounts[0]
    leaf=root/path.relative_to(origin)
    group=leaf
    groups=[]
    cap,usage=('memory.max','memory.current') if version==2 else ('memory.limit_in_bytes','memory.usage_in_bytes')
    while True:
        if version==2 and group==root and not (group/cap).exists():
            groups.append(dict(path=str(group),limit=None,usage=0,unlimited_v2_root=True))
        else:
            value=(group/cap).read_text().strip()
            used=int((group/usage).read_text())
            ceiling=None if value=='max' else int(value)
            groups.append(dict(path=str(group),limit=ceiling,usage=used))
            if used<0 or (ceiling is not None and ceiling-used<limit+reserve):
                raise ValueError(f'Insufficient cgroup headroom for direct reference: {group}')
        if group==root:
            break
        group=group.parent
    return dict(host=host,cgroups=groups,process_tree_budget=limit,reserved_bytes=reserve,
                controller_version=version,process_cgroup=relative,mount_point=str(root),mount_root=str(origin))


def verify_direct_memory_receipt(row):
    check=row.get('memory_preflight',{})
    budget=row['rss_limit']
    reserve=32*2**30
    groups=check.get('cgroups',[])
    if (check.get('process_tree_budget')!=budget or check.get('reserved_bytes')!=reserve
            or not groups or check.get('host',{}).get('MemAvailable',0)<budget+reserve
            or any(g['usage']<0 or (g['limit'] is not None and g['limit']-g['usage']<budget+reserve) for g in groups)):
        raise ValueError('C direct reference lacks a qualified host and ancestor cgroup memory preflight')
    paths=[PurePosixPath(g['path']) for g in groups]
    if 'controller_version' in check:
        root=PurePosixPath(check['mount_point'])
        relative=PurePosixPath(check['process_cgroup'])
        if check['mount_root']!='/' or check['controller_version'] not in (1,2) or not relative.is_absolute() or '..' in relative.parts:
            raise ValueError('Invalid recorded process memory cgroup')
        leaf=root/relative.relative_to('/')
    else:
        # Historical native v1 receipts used the host controller mount and
        # saved every actual path, leaf first. Preserve their original identity.
        root=PurePosixPath('/sys/fs/cgroup/memory')
        leaf=paths[0]
    if (not root.is_absolute() or not leaf.is_relative_to(root) or paths[0]!=leaf or paths[-1]!=root
            or len(set(paths))!=len(paths) or any(a.parent!=b for a,b in zip(paths,paths[1:]))):
        raise ValueError('Incomplete leaf-to-root memory preflight')

def resource_hours(ranks, allocation, seconds):
    match = re.fullmatch(r'([1-9]\d*)(?:\(x1\))?', str(allocation))
    if not match or ranks <= 0 or int(match[1]) < ranks:
        raise ValueError(f'Invalid single-node allocation {allocation} for {ranks} ranks')
    if seconds is not None and (not math.isfinite(seconds) or seconds < 0):
        raise ValueError('Invalid solver wall time')
    cpus = int(match[1])
    return dict(active_ranks=ranks, allocated_cpus=cpus,
                active_rank_hours=None if seconds is None else ranks*seconds/3600,
                allocated_core_hours=None if seconds is None else cpus*seconds/3600)


def formal_resources(row):
    """Only mandatory per-correction validation and receipt reporting may be active."""
    opts = row['linear']['effective_options']
    if not row['formal'] or row.get('start_step',0)!=0 or opts.get('-linear_componentwise_error') != 'false':
        raise ValueError('Formal sample includes the extended row diagnostic or lacks a formal declaration')
    for key, value in opts.items():
        extra = ('monitor' in key or key.endswith(('_converged_reason','_report','_profile','_log_view'))
                 or key == '-log_view')
        if extra and key not in ('-linear_report','-solver_report') and value.lower() not in ('false','0'):
            raise ValueError('Detailed monitoring enabled in formal sample: '+key)
    command = row['command']
    ranks = row['ranks']
    for key, expected in (('-n', str(ranks)), ('--map-by', 'core'), ('--bind-to', 'core')):
        if command.count(key) != 1 or command[command.index(key)+1] != expected:
            raise ValueError('Nonmatching MPI layout in formal command')
    if len(set(row['affinity'])) != ranks or len(row['affinity']) != ranks:
        raise ValueError('Invalid rank affinity in formal sample')
    threads = row.get('thread_environment')
    if threads is not None and threads != dict(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1'):
        raise ValueError('Thread settings changed in formal sample')
    cpus = resource_hours(ranks, row['allocation'], row['T_job'])['allocated_cpus']
    return (row['job'], cpus, ranks, tuple(row['affinity']), command[0])
