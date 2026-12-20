"""Opt-in element timing must preserve fields and report each rank/time step."""
import argparse
import math
from pathlib import Path
import re
import subprocess
import sys
from verify_schur import fields, ROOT

sys.path.insert(0,str(ROOT/'cases/poisson'))
from generate_mesh import write_mesh
sys.path.insert(0,str(ROOT/'cases/mechanics'))
from generate import write_mesh as write_mixed


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def write_high_valence_mesh(path):
    """Cone the cube boundary onto one node with 296 distinct neighbors."""
    write_mesh(path,7)
    lines=path.read_text().splitlines()
    nodes,elems=lines.index('$Nodes'),lines.index('$Elements')
    faces=[line for line in lines[elems+2:-1] if line.split()[1]=='2']
    surface={node for face in faces for node in face.split()[-3:]}
    points=[line for line in lines[nodes+2:elems-1] if line.split()[0] in surface]
    points.append('1 0.5 0.5 0.5')
    cells=[f'{i} 4 2 10 1 1 ' + ' '.join(face.split()[-3:])
           for i,face in enumerate(faces,len(faces)+1)]
    path.write_text('\n'.join(lines[:nodes+1]+[str(len(points))]+points+
                    ['$EndNodes','$Elements',str(len(faces)+len(cells))]+faces+cells+['$EndElements','']))
    return len(cells)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--executable',required=True)
    p.add_argument('--mpiexec',required=True)
    p.add_argument('--work',type=Path,required=True)
    p.add_argument('--threads',type=int,default=1)
    a=p.parse_args(); a.work.mkdir(parents=True,exist_ok=True)
    def run(cmd, label, error=None):
        result=subprocess.run(list(map(str,cmd)),text=True,stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT,timeout=60)
        (a.work/(label+'.log')).write_text(result.stdout)
        if error:
            require(result.returncode!=0 and error in result.stdout,result.stdout)
        else:
            require(result.returncode==0,result.stdout)
        return result.stdout
    def compare_slots(base,stem,reference,steps,expected_bytes):
        out=a.work/(stem+'-slots.vtu')
        log=run(base+['-fluid_aij_slots','-fluid_threads',a.threads,'-fluid_element_report',
                      '-output',out],stem+'-slots')
        reports=[dict(re.findall(r'(\w+)=([^\s]+)',line)) for line in log.splitlines()
                 if line.startswith('fluid_element_report ')]
        require(len(reports)==steps and all(r['matrix_mode']=='aij_slots' and
                int(r['matrix_cache_bytes'])==expected_bytes and int(r['threads_used'])==a.threads
                and int(r['matrix_entries'])>0 and int(r['jacobian_elements'])>0 for r in reports),
                'Unexpected direct SeqAIJ plan, slot width or thread count')
        actual=fields(out,1)
        require(reference and reference.keys()==actual.keys() and all(
                math.dist(reference[n],actual[n])<2e-9 for n in actual),
                'Direct SeqAIJ assembly changed velocity/pressure/reaction fields')
    for name,steps in [('steady',1),('transient',10),('rotated_channel',1)]:
        case=ROOT/'cases/fluid'/f'{name}.yaml'
        serial=None
        for ranks in (1,2):
            stem=f'{name}-r{ranks}'; part=a.work/(stem+'-part')
            run([a.executable,'-case',case,'-prepare',part,'-parts',ranks],stem+'-prepare')
            base=[a.mpiexec,'-n',ranks,a.executable,'-case',case,'-partition',part]
            outputs=[]
            for enabled in (False,True):
                label=stem+('-on' if enabled else '-off');out=a.work/(label+'.vtu')
                text=run(base+['-output',out]+(['-fluid_element_report'] if enabled else []),label)
                output=fields(out,ranks);outputs.append(output)
                require(bool(output),'Missing physical output')
                require(all(math.isfinite(v) for values in output.values() for v in values),'Nonfinite output')
                reports=[dict(re.findall(r'(\w+)=([^\s]+)',line)) for line in text.splitlines()
                         if line.startswith('fluid_element_report ')]
                if not enabled:
                    require(not reports,'Opt-out emitted element reports')
                    continue
                expected={(rank,step) for rank in range(ranks) for step in range(1,steps+1)}
                require(len(reports)==len(expected) and
                        {(int(r['rank']),int(r['step'])) for r in reports}==expected,'Missing/duplicate reports')
                for r in reports:
                    cells=int(r['local_cells']);res=int(r['residual_elements']);jac=int(r['jacobian_elements'])
                    require(r['threads_used']=='1' and r['kernel_scope']=='cell' and r['thread_scratch_bytes']=='0',
                            'Default path must stay single-threaded without batch buffers')
                    require(cells>0 and res>0 and jac>0,'Expected residual and Jacobian evaluations')
                    require(res%cells==0 and jac%cells==0,'Incomplete cell traversal')
                    for key in ('kernel_seconds','insert_seconds','matrix_setup_seconds'):
                        require(math.isfinite(float(r[key])) and float(r[key])>=0,'Invalid timer')
                    if name=='transient':
                        require(r['matrix_mode']=='block_coo','Missing fixed block graph')
                        entries=int(r['matrix_entries'])
                        require(0<entries<cells*16*16 and entries%16==0,'Uncompressed Tet4 graph')
                        require(entries*8+cells*16*4<=int(r['matrix_cache_bytes'])<=64*1024**2,
                                'Unexpected persistent block storage')
                    else:
                        require(r['matrix_mode']=='values' and int(r['matrix_cache_bytes'])==0,
                                'Unexpected graph for a one-step solve')
            x,y=outputs
            require(x.keys()==y.keys(),'On/off node sets differ')
            require(all(len(x[node])==len(y[node]) and
                        all(abs(v-w)<1e-12 for v,w in zip(x[node],y[node])) for node in x),
                    'Timing changed velocity/pressure/reaction output')
            if name=='transient':
                out=a.work/(stem+'-reference.vtu')
                log=run(base+['-fluid_coo','false','-fluid_element_report','-output',out],stem+'-reference')
                require(log.count('matrix_mode=values ')==steps*ranks,'Explicit reference path ignored')
                reference=fields(out,ranks)
                require(reference.keys()==x.keys() and all(
                    len(x[n])==len(reference[n]) and
                    all(abs(v-w)<2e-9 for v,w in zip(x[n],reference[n])) for n in x),
                    'Block assembly changed velocity/pressure/reaction output')
                # A zero cap must select the reference path on every rank,
                # including when the cells are evaluated in parallel.
                out=a.work/(stem+'-zero-budget.vtu')
                log=run(base+['-fluid_matrix_cache_mb',0,'-fluid_threads',a.threads,
                              '-fluid_element_report','-output',out],stem+'-zero-budget')
                require(log.count('matrix_mode=values ')==steps*ranks,'Ignored zero matrix cache budget')
                values=fields(out,ranks)
                require(reference.keys()==values.keys() and all(
                    math.dist(reference[n],values[n])<2e-9 for n in reference),'Budget fallback changed fields')
                if ranks==1:
                    compare_slots(base,stem,reference,steps,cells*16)
                    for option,reason in [(['-fluid_coo','false'],'cannot be combined'),
                                          (['-fluid_matrix_cache_mb',0],'exceeds -fluid_matrix_cache_mb')]:
                        run(base+['-fluid_aij_slots',*option],stem+option[0],reason)
                else:
                    run(base+['-fluid_aij_slots'],stem+'-slots-mpi','requires one MPI rank')
            if serial is None:serial=x
            require(serial.keys()==x.keys(),'Rank node sets differ')
            require(all(len(serial[node])==len(x[node]) and
                        all(abs(v-w)<2e-8 for v,w in zip(serial[node],x[node])) for node in x),
                    'Rank output mismatch')
            print(name,ranks,'on/off fields, counts and timers passed',flush=True)
    for kind,model in [('star','fluid/stokes'),('mixed','mechanics/shear')]:
        mesh=a.work/(kind+'-slots.msh')
        if kind=='star':
            expected_bytes=write_high_valence_mesh(mesh)*16*4
        else:
            counts=write_mixed(mesh,'hybrid',4)
            expected_bytes=sum(counts[t]*n*n for t,n in ((4,4),(5,8),(6,6),(7,5)))
        base=[a.executable,'-case',ROOT/'cases'/(model+'.yaml'),'-mesh',mesh]
        out=a.work/(kind+'-reference.vtu')
        run(base+['-output',out],kind+'-reference')
        compare_slots(base,kind,fields(out,1),1,expected_bytes)
    if a.threads>1:
        # Cover a second Jacobian tile, different topology strides, and
        # batched off-process contributions in the two COO representations.
        for kind,ranks,mode in [('warped',1,'block_coo'),('hybrid',2,'coo')]:
            mesh=a.work/(kind+'.msh')
            if kind=='warped':
                write_mesh(mesh,5,warp=True)  # 750 Tet4
                case=ROOT/'cases/fluid/transient.yaml'
            else:
                write_mixed(mesh,kind,4)
                case=ROOT/'cases/mechanics/shear.yaml'
            part=a.work/(kind+'-part')
            run([a.executable,'-case',case,'-mesh',mesh,'-prepare',part,'-parts',ranks],kind+'-prepare')
            base=[a.mpiexec,'-n',ranks,a.executable,'-case',case,'-partition',part,'-fluid_element_report']
            if mode=='coo':base+=['-fluid_coo']
            else:base+=['-stop_after',2,'-fluid_matrix_cache_mb',8]
            for count in (1,a.threads):
                label=f'{kind}-t{count}'
                out=a.work/(label+'.vtu')
                log=run(base+['-fluid_threads',count,'-output',out],label)
                values=fields(out,ranks)
                if count==1:
                    serial=values
                    continue
                reports=[dict(re.findall(r'(\w+)=([^\s]+)',line)) for line in log.splitlines()
                         if line.startswith('fluid_element_report ')]
                require(len(reports)==2 and all(r['matrix_mode']==mode and r['kernel_scope']=='tile'
                    and int(r['threads_used'])==count and 0<int(r['thread_scratch_bytes'])<=6*1024**2
                    and float(r['kernel_seconds'])>0 and float(r['insert_seconds'])>0 for r in reports),
                    'Missing bounded OpenMP batch timing or unexpected matrix plan')
                require(serial and serial.keys()==values.keys() and all(
                    math.dist(serial[n],values[n])<2e-9 for n in serial),'Threaded assembly changed fields')
            print(kind,ranks,mode,'threaded fields and timing passed',flush=True)


if __name__=='__main__':main()
