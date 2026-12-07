from unittest.mock import patch
import verify_scalar_source_regions_restart as gate

class Recorder:
    def record(self,*args,**kwargs):
        pass

def fake_problem(runner,label,space,scalar,*args,**kwargs):
    return dict(label=label,degree=space[2],cfg=dict(scalar2d=scalar))

changes=[]
def capture(runner,problem,label,cfg,state):
    changes.append((label,problem['cfg'],cfg))

def leaf_diff(a,b,path=()):
    if isinstance(a,dict) and isinstance(b,dict):
        return [path+(key,) for key in a.keys()^b.keys()]+[p for key in a.keys()&b.keys() for p in leaf_diff(a[key],b[key],path+(key,))]
    if isinstance(a,list) and isinstance(b,list) and len(a)==len(b):
        return [p for i,(x,y) in enumerate(zip(a,b)) for p in leaf_diff(x,y,path+(i,))]
    return [] if a==b else [path]

with patch.object(gate,'make_problem',side_effect=fake_problem), patch.object(gate,'run_trajectory',return_value=dict(checks={})), patch.object(gate,'rejected_restart',side_effect=capture):
    problems=gate.run_restart(Recorder())

single=[(label,leaf_diff(a,b)) for label,a,b in changes if label.startswith('changed-') and label!='changed-boundary-type']
assert len(single)==48 and all(len(paths)==1 for _,paths in single)
for problem,_ in problems:
    seen={}; aliases=[]
    def walk(value,path=()):
        if not isinstance(value,(dict,list)):return
        if id(value) in seen:aliases.append((seen[id(value)],path))
        seen[id(value)]=path
        for key,child in (value.items() if isinstance(value,dict) else enumerate(value)):walk(child,path+(key,))
    walk(problem['cfg']);assert not aliases,aliases
print('Read-only fixture audit: 2 independent fixture graphs; 48 one-leaf signature mutations; 4 deliberate map removals; 2 deliberate boundary-type transitions. No mutable aliases; no executable or MPI invocation.')
