"""Check the original VEMhub quarter-ring grids against the circular analytic
solution and independently reconstructed polygonal weak equations. stdlib only.
Run python3 check_thermal.py [hub-thermal1.vtu ...] after solving the cases.
"""
from pathlib import Path
from math import log, pi, hypot, sqrt, isfinite
import json
import sys
from xml.etree.ElementTree import parse

FOLDER=Path.cwd()
a,b,k,amp,E,nu,alpha=20.,60.,20.,500.,460000.,.3,7.4e-6
L=log(b/a)
q_exact=(pi/2)*k*amp/L

def exact(x,y):
    """T=A log(r/a), A=amp/log(b/a).  Axisymmetric plane stress solves
    u'' + u'/r - u/r^2 = (1+nu) alpha T' with sigma_rr(a)=sigma_rr(b)=0.
    e_tt=u/r=(sigma_tt-nu sigma_rr)/E+alpha T determines displacement.
    """
    r=hypot(x,y)
    h=log(r/a)
    t=amp*h/L
    scale=alpha*E*amp/(2*L)
    c=L*b*b/(b*b-a*a)
    sr=scale*(c*(1-a*a/(r*r))-h)
    st=scale*(c*(1+a*a/(r*r))-1-h)
    et=(st-nu*sr)/E+alpha*t
    return t,et*x,et*y,sr,st

def require(ok,msg):
    if not ok: raise ValueError(msg)

def check(filename):
    path=Path(filename)
    case=json.loads(path.with_suffix('.yaml').read_text())
    x,cells=case['points'],case['cells']
    n=len(x)
    piece=parse(path).find('UnstructuredGrid/Piece')
    require(int(piece.get('NumberOfPoints'))==n and int(piece.get('NumberOfCells'))==len(cells),'wrong sizes')
    def read(section, name, width, count):
        query=f"{section}/DataArray"+(f"[@Name='{name}']" if name else '')
        arr=piece.find(query)
        require(arr is not None and arr.get('format')=='ascii' and
                int(arr.get('NumberOfComponents','1'))==width, f'bad field {name}')
        v=list(map(float,arr.text.split()))
        require(len(v)==count*width and all(map(isfinite,v)), f'wrong size or nonfinite {name}')
        return v if width==1 else [v[i:i+width] for i in range(0,len(v),width)]
    require(read('Points','',3,n)==[p+[0.] for p in x], 'point ordering mismatch')
    t=read('PointData','temperature',1,n)
    u=read('PointData','displacement',3,n)
    sig=read('CellData','stress',3,len(cells))
    require(all(v[2]==0 for v in u), 'z displacement')
    hot={i for i,p in enumerate(x) if hypot(*p)>59.9}
    cold={i for i,p in enumerate(x) if hypot(*p)<20.01}
    require(max(abs(t[i]-amp) for i in hot)<1.e-7 and max(abs(t[i]) for i in cold)<1.e-7, 'wrong temperature BC')
    fixed={(i,j) for i,p in enumerate(x) for j in range(2) if p[j]<.01}
    require(max(abs(u[i][j]) for i,j in fixed)<1.e-10,'wrong displacement BC')
    temp_sqr=disp_sqr=disp_ref=0.
    t_max=0.
    for p,T,U in zip(x,t,u):
        t0,v,w,_,_=exact(*p)
        t_max=max(t_max,abs(T-t0))
        temp_sqr+=(T-t0)**2
        disp_sqr+=(U[0]-v)**2+(U[1]-w)**2
        disp_ref+=v*v+w*w
    t_rms=sqrt(temp_sqr/n)
    u_rel=sqrt(disp_sqr/disp_ref)
    err_s=ref_s=int_xx=int_yy=stress_abs=0.
    q=[0.]*n
    force=[[0.,0.] for i in x]
    norm_ref=0.
    for c,(xx,yy,xy) in zip(cells,sig):
        nv=len(c)
        # Edge integrals of linear traces give the cell mean gradient.
        gradient=[[0.,0.] for _ in c]
        area=cx=cy=0.
        for i in range(nv):
            x0,y0=x[c[i-1]]
            x1,y1=x[c[i]]
            z=x0*y1-y0*x1
            area+=.5*z
            cx+=(x0+x1)*z/6
            cy+=(y0+y1)*z/6
            for j in (i-1,i):
                gradient[j][0]+=.5*(y1-y0)
                gradient[j][1]+=.5*(x0-x1)
        require(area>0,'unexpected winding')
        cx/=area; cy/=area
        g=[(i/area,j/area) for i,j in gradient]
        _,_,_,sr,st=exact(cx,cy)
        cs=cx/hypot(cx,cy); sn=cy/hypot(cx,cy)
        rr=xx*cs**2+yy*sn**2+2*xy*cs*sn
        tt=xx+yy-rr
        rt=(yy-xx)*cs*sn+xy*(cs*cs-sn*sn)
        err_s+=area*((rr-sr)**2+(tt-st)**2+2*rt**2)
        ref_s+=area*(sr*sr+st*st)
        int_xx+=area*xx; int_yy+=area*yy
        # R^T R applied as two projections of each field separately.
        xbar=sum(x[i][0] for i in c)/nv; ybar=sum(x[i][1] for i in c)/nv
        off=[(x[i][0]-xbar,x[i][1]-ybar) for i in c]
        def project(values):
            avg=sum(values)/nv
            gx=sum(dx*(v-avg) for (dx,dy),v in zip(g,values))
            gy=sum(dy*(v-avg) for (dx,dy),v in zip(g,values))
            r=[v-avg-gx*dx-gy*dy for (dx,dy),v in zip(off,values)]
            mx=sum(dx*v for (dx,dy),v in zip(off,r))
            my=sum(dy*v for (dx,dy),v in zip(off,r))
            return avg,gx,gy,[v-sum(r)/nv-gx*mx-gy*my for (gx,gy),v in zip(g,r)]
        mean,tx,ty,zt=project([t[i] for i in c])
        _,ux,uy,zx=project([u[i][0] for i in c])
        _,vx,vy,zy=project([u[i][1] for i in c])
        thermal=alpha*mean*E/(1-nu)
        sx=E/(1-nu**2)*(ux+nu*vy)-thermal
        sy=E/(1-nu**2)*(vy+nu*ux)-thermal
        sxy=E/(2*(1+nu))*(uy+vx)
        stress_abs=max(stress_abs,abs(sx-xx),abs(sy-yy),abs(sxy-xy))
        for i,(dx,dy),ht,hx,hy in zip(c,g,zt,zx,zy):
            q[i]+=k*(area*(tx*dx+ty*dy)+ht)
            force[i][0]+=area*(dx*xx+dy*xy)+E/(1+nu)*hx
            force[i][1]+=area*(dx*xy+dy*yy)+E/(1+nu)*hy
            norm_ref+=(area*thermal)**2*(dx*dx+dy*dy)
    s_rel=sqrt(err_s/ref_s)
    # Allowed affine test fields (x,0) and (0,y) do no work on constrained
    # symmetry lines. The stabilization term vanishes on both test fields.
    affine=max(abs(int_xx),abs(int_yy))/(alpha*E*amp*(pi/4)*(b*b-a*a))
    hot_q=sum(q[i] for i in hot)
    cold_q=sum(q[i] for i in cold)
    flux_bal=abs(hot_q+cold_q)/q_exact
    flux_error=abs(hot_q/q_exact-1)
    eq_t=sqrt(sum(v*v for i,v in enumerate(q) if i not in hot|cold))/q_exact
    eq_u=sqrt(sum(v*v for i,f in enumerate(force) for j,v in enumerate(f) if (i,j) not in fixed)/norm_ref)
    print(f'{path.stem} cells={len(cells)} T_rms={t_rms:.9g} T_max={t_max:.9g} '
          f'u_rel={u_rel:.9g} stress_rel={s_rel:.9g} Q_hot={hot_q:.9g} Q_rel={flux_error:.5g} '
          f'flux_balance={flux_bal:.4g} affine_balance={affine:.4g} heat_free={eq_t:.4g} '
          f'elastic_free={eq_u:.4g} stress_recovery_abs={stress_abs:.4g}')
    require(t_rms<5. and t_max<10., 'temperature differs from ideal ring')
    require(u_rel<.05 and s_rel<.25, 'displacement or stress differs from ideal ring')
    require(flux_error<.03,'flux differs from ideal ring')
    require(max(eq_u,eq_t,affine,flux_bal)<1e-7, 'discrete heat/force imbalance')
    require(stress_abs<1e-6,'inconsistent plane-stress recovery')
    return t_rms,u_rel,s_rel

if __name__=='__main__':
    paths=sys.argv[1:] or [FOLDER/f'hub-thermal{i}.vtu' for i in (1,2,3)]
    metrics=[check(p) for p in paths]
    if not sys.argv[1:]:
        require(all(f<c for f,c in zip(metrics[-1],metrics[0])), 'finest grid must improve over coarsest')
