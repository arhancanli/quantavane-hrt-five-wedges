"""Section 6 of the paper "The cyclic entropy inequality for five wedges of a disc at different times", a check of the value 0.0932 (s = 1, all times zero).

Surface over the sector |phi| < g of the unit disc (g = half angle), written as a radial graph w = ln|X - p0| over the half-sphere of directions
from p0 = (c, 0); there w has finite boundary values.  The functional int (sqrt(1 + w_chi^2 + w_psi^2/sin^2 chi) - 1) sin chi / cos^2 chi is
minimized with linear finite elements and Newton's method.  No code in common with disc_table.py, which uses polynomials and fluxes.
Printed: exc = int sinh(eta) (dl - d eta) over the section phi = 0 from the axis to the arc, that is e(1) - (1/eps - 1) = Lambda(arc) - Lambda(p1),
and the height at which the surface crosses the axis.
Exact control: for g = 90 degrees exc = 1 - E0 = 0.263710 (half_disc_and_corner.py computes E0 = 0.736290 from a closed form).
Controls that must be noticed: a functional with a wrong weight, and the coarsest mesh.  Floating point, no error bounds."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl, sys, time
def grade(a,b,n,p,left,right):
    u=np.linspace(0,1,n+1)
    if left and right: v=np.where(u<.5,.5*(2*u)**p,1-.5*(2-2*u)**p)
    elif right: v=1-(1-u)**p
    elif left: v=u**p
    else: v=u
    return a+(b-a)*v
def solve(gdeg,c,n,p=2.,start=None,npic=12,power=2.):
    g=np.radians(gdeg); P=np.array([np.cos(g),np.sin(g)])-[c,0]; psc=np.arctan2(P[1],P[0])
    n1=int(n*.6); ps=np.concatenate([grade(0,psc,n1,p,False,True),grade(psc,np.pi,n-n1,p,True,True)[1:]])
    if abs(gdeg-90)<1e-9: ps=np.concatenate([grade(0,psc,n1,p,False,True),grade(psc,np.pi,n-n1,p,True,False)[1:]])
    ch=np.pi/2-grade(0,np.pi/2,n,p,True,False)[::-1]; ch[0]=0.; ch[-1]=np.pi/2       # increasing, fine near pi/2
    # distance from p0 to the edge
    def dist(s):
        if s<=psc+1e-14: return -c*np.cos(s)+np.sqrt(1-(c*np.sin(s))**2)
        # ray (c+R cos s, R sin s) meets the radius of direction g:  sin(g)(c+R cos s)=cos(g) R sin s
        return c*np.sin(g)/np.sin(s-g) if s<np.pi-1e-14 or gdeg!=180 else c
    w_b=np.log([dist(s) for s in ps]); m=len(ps)
    idx=np.zeros((n+1,m),int); idx[1:]=1+np.arange(n*m).reshape(n,m); N=1+n*m
    CH=np.repeat(ch[:,None],m,1); PS=np.repeat(ps[None],n+1,0)
    I,J=[a.ravel() for a in np.meshgrid(np.arange(n),np.arange(m-1),indexing='ij')]
    Ts=[]
    for T,keep in [([(I,J),(I+1,J),(I+1,J+1)],np.ones(len(I),bool)),([(I,J),(I+1,J+1),(I,J+1)],I>0)]:
        e=np.stack([CH[t][keep] for t in T],1); q=np.stack([PS[t][keep] for t in T],1); k=np.stack([idx[t][keep] for t in T],1)
        D=(e[:,1]-e[:,0])*(q[:,2]-q[:,0])-(e[:,2]-e[:,0])*(q[:,1]-q[:,0])
        bx=np.stack([q[:,1]-q[:,2],q[:,2]-q[:,0],q[:,0]-q[:,1]],1)/D[:,None]
        by=np.stack([e[:,2]-e[:,1],e[:,0]-e[:,2],e[:,1]-e[:,0]],1)/D[:,None]
        ec=e.mean(1); Ts.append((k,bx,by/np.sin(ec)[:,None],np.sin(ec)/np.cos(ec)**power*abs(D)/2))
    k,B1,B2,A=[np.concatenate([Ts[0][i],Ts[1][i]]) for i in range(4)]
    fix=np.zeros(N,bool); fix[idx[n]]=True; w=np.zeros(N); w[idx[n]]=w_b; w[0]=w_b.mean()
    for j in range(1,n): w[idx[j]]=w[0]+(w_b-w[0])*np.sin(ch[j])
    free=np.where(~fix)[0]
    def parts(w): a=(B1*w[k]).sum(1); b=(B2*w[k]).sum(1); return a,b,np.sqrt(1+a*a+b*b)
    def dE(w,d): a,b,S=parts(w); a1,b1,S1=parts(w+d); return (A*((a1-a)*(a1+a)+(b1-b)*(b1+b))/(S1+S)).sum()
    # start: interpolated coarse solution if given; then Picard steps (lagged weights: the functional is convex and never grows), then Newton with line search
    if start is not None:
        c0,p0_,W0=start; f=np.array([np.interp(ps,p0_,W0[i]) for i in range(len(c0))]); g2=np.array([np.interp(ch,c0,f[:,j]) for j in range(m)]).T
        for j in range(1,n): w[idx[j]]=g2[j]
        w[0]=g2[0].mean()
    def mat(H): return sp.csr_matrix((H.ravel(),(np.repeat(k,3,1).ravel(),np.tile(k,(1,3)).ravel())),(N,N))[free][:,free].tocsc()
    st=[]
    for it in range(60):
        a,b,S=parts(w); cc=A/S; v=B1*a[:,None]+B2*b[:,None]; gr=np.bincount(k.ravel(),(cc[:,None]*v).ravel(),N)
        H=cc[:,None,None]*(B1[:,:,None]*B1[:,None,:]+B2[:,:,None]*B2[:,None,:])
        pic=it<npic
        if not pic: H=H-(cc/(S*S))[:,None,None]*v[:,:,None]*v[:,None,:]
        d=np.zeros(N); d[free]=-sl.spsolve(mat(H),gr[free]); s0=gr@d; t=1.
        if not pic:
            while dE(w,t*d)>1e-4*t*s0 and t>1e-3 and abs(s0)>1e-11: t/=2
        w+=t*d; st.append(t)
        if not pic and abs(s0)<1e-14 : break
    # section phi = 0: directions psi = pi (towards v0) and psi = 0
    r0=w[idx[:,0]]; r1=w[idx[:,-1]]
    x=np.concatenate([c-np.exp(r1[::-1])*np.sin(ch[::-1]),(c+np.exp(r0)*np.sin(ch))[1:]])
    z=np.concatenate([np.exp(r1[::-1])*np.cos(ch[::-1]),(np.exp(r0)*np.cos(ch))[1:]]); z=np.maximum(z,1e-300)
    pos=np.where(x>0)[0][0]
    if pos>0 and gdeg!=90:
        f=x[pos]/(x[pos]-x[pos-1]); z0=z[pos]*(1-f)+z[pos-1]*f; x=np.concatenate([[0],x[pos:]]); z=np.concatenate([[z0],z[pos:]])
    else: z0=0.; q=np.where((z>.01)|(x>.1))[0]; x=x[q]; z=z[q]
    x=x[:-1]; z=z[:-1]                       # last node lies on the edge
    eta=np.arcsinh(x/z); lr=.5*np.log(x*x+z*z); de=np.diff(eta); dw=np.diff(lr); em=(eta[1:]+eta[:-1])/2
    dl=np.sqrt(de**2+(np.cosh(em)*dw)**2); exc=(np.sinh(em)*(dl-de)).sum()
    return exc,z0,it,abs(s0),min(st),N,(ch,ps,w[idx])
ok=True
def check(text,c):
    global ok; ok=ok and bool(c); print(('ok      ' if c else 'FAILED  ')+text,flush=True)
def family(gdeg,c):
    start=None; out=[]
    for n in (20,40,80,160):
        r=solve(gdeg,c,n,start=start); start=r[6]; out.append(r)
        print('half angle %g, c = %g, mesh %3d: exc %.5f  height on the axis %.5f  Newton residual %.0e'%(gdeg,c,n,r[0],r[1],r[3]),flush=True)
    return out
if __name__=='__main__':
    EX=1-0.736290
    A=family(90,.35); err=[EX-r[0] for r in A]
    print('half disc: exact value %.5f, errors %s, quotients %s'%(EX,' '.join('%.4f'%e for e in err),' '.join('%.2f'%(err[i]/err[i+1]) for i in range(3))))
    check('half disc: the error is below 0.0010 on the last mesh and falls by more than 2.5 at each halving',abs(err[3])<.0010 and all(err[i]/err[i+1]>2.5 for i in range(3)))
    B=family(108,.35); C=family(108,.5)
    check('wedge of 144 degrees: exc = 0.0932 +- 0.0002 from two base points',all(abs(r[-1][0]-.0932)<.0002 for r in (B,C)))
    check('wedge of 144 degrees: the axis is crossed at the height 0.445 +- 0.001',all(abs(r[-1][1]-.445)<.001 for r in (B,C)))
    check('all Newton iterations converged',all(r[3]<1e-10 for q in (A,B,C) for r in q))
    w=solve(90,.35,40,power=2.2); check('control: with a wrong weight in the functional the half disc gives %.4f, and this is noticed'%w[0],abs(w[0]-A[1][0])>.005)
    check('control: the coarsest mesh is not good enough for the half disc',abs(err[0])>.0010)
    print('RESULT ALL CHECKS PASSED' if ok else 'RESULT SOME CHECKS FAILED'); sys.exit(0 if ok else 1)
