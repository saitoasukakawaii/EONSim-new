from baseline import spec, options
ARMS=('base','predict','paired','global2','joint2')
def profile(grid,arm,n,stage):
    assert arm in ARMS
    x=spec(grid,'M0N4',n,stage)
    if arm in ('global2','joint2'):
        # Keep exactly the same impedance model as the matched baseline.
        x.update({k:v for k,v in options(grid+'-trace-pod.opts').items() if k.startswith('-trace_response_')})
        x.update({'-pc_trace_response':'subspace','-pc_trace_rank':'2','-pc_trace_samples':'4',
                  '-pc_trace_fit':'true' if grid=='257' else 'false','-pc_trace_adapt_report':'true'})
    if arm in ('predict','paired','joint2'):
        x['-pc_trace_predict_level']='1' if arm=='predict' else '2'
    return x
