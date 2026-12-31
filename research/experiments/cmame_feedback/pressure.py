from baseline import spec, options
ARMS=('base','press2','press4','jointp4','predict','paired','global2','joint2','trip2','trip4','combined4','weak','early','late','strong','revtrip4')
CONDENSE={'press2':2,'press4':4,'jointp4':4}
GLOBAL=('global2','joint2','combined4','jointp4')
PRED={'predict':'1','paired':'2','combined4':'2','joint2':'2','jointp4':'2'}
REV={'weak':'weak','early':'early','late':'late','strong':'strong','revtrip4':'weak'}
RANK={'trip2':2,'trip4':4,'combined4':4,'revtrip4':4,**CONDENSE}
def profile(grid,arm,n,stage):
    assert arm in ARMS
    x=spec(grid,'M0N4',n,stage)
    if arm in GLOBAL:
        # Keep exactly the same impedance model as the matched baseline.
        x.update({k:v for k,v in options(grid+'-trace-pod.opts').items() if k.startswith('-trace_response_')})
        x.update({'-pc_trace_response':'subspace','-pc_trace_rank':'2','-pc_trace_samples':'4',
                  '-pc_trace_fit':'true' if grid=='257' else 'false','-pc_trace_adapt_report':'true'})
    if arm in PRED:
        x['-pc_trace_predict_level']=PRED[arm]
    if arm in CONDENSE: x['-pc_trip_condense']='true'
    if arm in REV:
        x={('-rcr_bulk_'+k[1:]) if k.startswith('-fieldsplit_') else k:v
           for k,v in x.items() if not k.startswith(('-pc_trace_','-trace_response_'))}
        x['-pc_rev_mode']=REV[arm]
        x['-pc_plan_rcr_ports']='true'
    if arm in RANK: x['-pc_trip_rank']=str(RANK[arm])
    return x
