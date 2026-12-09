from pathlib import Path
import csv,json,time
import numpy as np

def skew(v):
    x,y,z=v
    return np.array([[0.,-z,y],[z,0.,-x],[-y,x,0.]])

def axes(xi,xj):
    x=xj-xi; L=np.linalg.norm(x);x=x/L
    ref=np.array([0.,0.,1.]) if abs(x[2])<=.95 else np.array([1.,0.,0.])
    y=np.cross(ref,x);y/=np.linalg.norm(y);z=np.cross(x,y)
    return np.array([x,y,z]),L

def local_stiffness(E,G,A,I,L):
    k=np.zeros((12,12))
    for idx,v in [([0,6],E*A/L),([3,9],G*2*I/L)]: k[np.ix_(idx,idx)]=v*np.array([[1.,-1.],[-1.,1.]])
    c1=12*E*I/L**3;c2=6*E*I/L**2;c3=4*E*I/L;c4=2*E*I/L
    q=np.array([[c1,c2,-c1,c2],[c2,c3,-c2,c4],[-c1,-c2,c1,-c2],[c2,c4,-c2,c3]])
    k[np.ix_([1,5,7,11],[1,5,7,11])]=q
    signs=np.diag([1.,-1.,1.,-1.]);k[np.ix_([2,4,8,10],[2,4,8,10])]=signs@q@signs
    return k

def scaled_solve(K,F):
    s=1/np.sqrt(np.diag(K));return s[:,None]*np.linalg.solve(s[:,None]*K*s[None,:],s[:,None]*F)

class Tower:
    def __init__(self,inputs):
        t=time.perf_counter();self.inputs=Path(inputs)
        self.p=json.loads((self.inputs/'model_parameters.json').read_text())
        self.nodes=np.loadtxt(self.inputs/'nodes.csv',delimiter=',',skiprows=1)[:,1:]
        self.mem=np.genfromtxt(self.inputs/'members.csv',delimiter=',',names=True)
        nd=6*len(self.nodes);self.nd=nd;self.ne=len(self.mem)
        fixed=np.ravel([np.arange(6*(n-1),6*n) for n in self.p['BaseNodes']])
        slaves=np.ravel([np.arange(6*(n-1),6*n) for n in self.p['TopSlaveNodes']])
        indep=np.setdiff1d(np.arange(nd),np.r_[fixed,slaves]);self.indep=indep;self.fixed=fixed
        C=np.zeros((nd,len(indep)));C[indep,np.arange(len(indep))]=1
        master=self.p['MasterNode'][0]-1;md=np.arange(6*master,6*master+6);self.master_dofs=md
        cols=np.searchsorted(indep,md)
        for n in self.p['TopSlaveNodes']:
            r=self.nodes[n-1]-self.nodes[master]
            B=np.block([[np.eye(3),-skew(r)],[np.zeros((3,3)),np.eye(3)]])
            C[np.ix_(np.arange(6*(n-1),6*n),cols)]=B
        self.C=C;K=np.zeros((nd,nd));self.elements=[]
        for row in self.mem:
            ni=int(row['NodeI'])-1;nj=int(row['NodeJ'])-1
            R,L=axes(self.nodes[ni],self.nodes[nj]);T=np.kron(np.eye(4),R)
            D=row['D_mm'];th=row['T_mm'];A=np.pi*th*(D-th);I=np.pi/64*(D**4-(D-2*th)**4)
            k=local_stiffness(self.p['E'],self.p['G'],A,I,L)
            ix=np.r_[np.arange(6*ni,6*ni+6),np.arange(6*nj,6*nj+6)]
            K[np.ix_(ix,ix)]+=T.T@k@T
            self.elements.append({'ix':ix,'k':k,'T':T,'R':R,'A':A,'I':I,'W':2*I/D,'L':L})
        self.Kfull=K;self.K=C.T@K@C
        F6=np.zeros((nd,6));F6[md]=np.eye(6);self.F6=F6;self.Fr6=C.T@F6
        self.q6=scaled_solve(self.K,self.Fr6);self.u6=C@self.q6
        self.F=self.Fr6[:,3:6];self.u0=self.q6[:,3:6]
        self.selected=self.p['SpringElementID']-1;self.rot=self.p['SpringLocalDOF']-1
        el=self.elements[self.selected];self.d=float(el['k'][self.rot,self.rot]);self.kref=self.d
        pg=np.zeros(nd);pg[el['ix']]=el['T'].T@el['k'][:,self.rot]
        self.pg=pg;self.pvec=C.T@pg;self.z=scaled_solve(self.K,self.pvec[:,None])[:,0]
        self.c=float(self.pvec@self.z);self.b=self.pvec@self.u0
        self.f0=self.recover(self.u0,np.zeros(3))
        self.f1=self.recover(self.z[:,None]*self.b[None,:],-self.b)
        self.preparation_seconds=time.perf_counter()-t
    def recover(self,q,delta):
        u=self.C@q;out=np.zeros((self.ne,12,q.shape[1]))
        for e,el in enumerate(self.elements):
            v=el['T']@u[el['ix']]
            if e==self.selected:v[self.rot]+=delta
            out[e]=el['k']@v
        return out
    def weight(self,theta): return 0. if np.isinf(theta) else 1/(self.d*(1+theta)-self.c)
    def analytic(self,theta):
        w=self.weight(theta)
        return self.u0+self.z[:,None]*self.b[None,:]*w,-self.b*w,self.f0+self.f1*w
    def direct(self,theta,augmented=False):
        k=self.d*theta
        if augmented:
            K=np.block([[self.K,self.pvec[:,None]],[self.pvec[None,:],np.array([[self.d+k]])]])
            F=np.vstack([self.F,np.zeros((1,3))]);sol=scaled_solve(K,F);q=sol[:-1];delta=sol[-1]
        else:
            K=self.K-np.outer(self.pvec,self.pvec)/(self.d+k);q=scaled_solve(K,self.F)
            delta=-(self.pvec@q)/(self.d+k)
        return q,delta,self.recover(q,delta)
    def coefficients(self,phi_step=1.25):
        phi=np.deg2rad(np.arange(0,360,phi_step));nphi=len(phi)
        out=[]
        for forces in [self.f0,self.f1]:
            a=np.zeros((self.ne,2,nphi,3))
            for e,el in enumerate(self.elements):
                for end in [0,1]:
                    f=forces[e,6*end+np.array([0,4,5])]
                    a[e,end]=(2*end-1)*(f[0]/el['A']+np.sin(phi)[:,None]*f[1]/el['W']-np.cos(phi)[:,None]*f[2]/el['W'])
            out.append(a.reshape(-1,3))
        cls=np.repeat(self.mem['MemberClass'].astype(int),2*nphi)
        beta=np.repeat(1.265*np.maximum(1,(self.mem['T_mm']/25)**.25),2*nphi)
        metadata=np.column_stack([np.repeat(np.arange(1,self.ne+1),2*nphi),np.tile(np.repeat([1,2],nphi),self.ne),np.tile(np.rad2deg(phi),2*self.ne)])
        return out[0],out[1],cls,beta,metadata

class Kernels:
    def __init__(self,inputs):
        rows=list(csv.DictReader((Path(inputs)/'spectra_bins.csv').open(encoding='utf-8-sig')))
        self.spec={};self.groups={}
        for channel in ['My','Mz']:
            a=np.array([[float(r[k]) for k in ['Mean_Nmm','Range_Nmm','Count']] for r in rows if r['Channel']==channel])
            self.spec[channel]=a
            for mean in [True,False]:
                groups=[];m=a[:,0] if mean else np.zeros(len(a))
                for v in np.unique(m):
                    take=m==v;rr,inv=np.unique(a[take,1]/1e10,return_inverse=True);nn=np.bincount(inv,weights=a[take,2])
                    groups.append((v,rr,np.r_[0.,np.cumsum(nn*rr**5)],np.r_[np.cumsum((nn*rr**3)[::-1])[::-1],0.]))
                self.groups[channel,mean]=groups
    def damage(self,a,cls,beta,channel,mean=True):
        a=np.atleast_1d(np.asarray(a));cls=np.broadcast_to(cls,a.shape);beta=np.broadcast_to(beta,a.shape)
        a1=np.where(cls==1,10**11.855,10**11.261);a2=np.where(cls==1,10**15.091,10**14.101)
        knee=np.sqrt(a2/a1);norm=knee**3/a1;D=np.zeros_like(a);v=beta*np.abs(a)*1e10/knee
        for m,r,lo,hi in self.groups[channel,mean]:
            den=1-np.maximum(a*m/345,0)
            if np.any(den<=0):raise ValueError('Correction pole in registered coefficient set')
            t=v/den;threshold=np.full_like(t,np.inf);np.divide(1,t,out=threshold,where=t>0)
            ix=np.searchsorted(r,threshold,side='right')
            D+=norm*(t**5*lo[ix]+t**3*hi[ix])
        return D
    def dense(self,a,cls,beta,channel,mean=True):
        a=np.atleast_1d(a);s=self.spec[channel]
        den=1-np.maximum(a[:,None]*s[:,0]/345,0) if mean else np.ones((len(a),len(s)))
        x=beta[:,None]*np.abs(a[:,None])*s[:,1]/den
        a1=np.where(cls==1,10**11.855,10**11.261);a2=np.where(cls==1,10**15.091,10**14.101)
        return (np.where(x<np.sqrt(a2/a1)[:,None],x**5/a2[:,None],x**3/a1[:,None])*s[:,2]).sum(axis=1)

def directional_extrema(a):
                                                                     
    r=np.hypot(a[:,0],a[:,1]);angle=np.arctan2(-a[:,0],a[:,1])
    delta=angle-np.rint(angle/(np.pi/36))*(np.pi/36)
    return r*np.cos(delta)

def direction_nearest(a,b):
                                                                              
    result=np.zeros(len(a));angles=np.deg2rad(np.arange(0,180,5))
    for angle in angles:
        x=-np.sin(angle)*a[:,0]+np.cos(angle)*a[:,1]
        y=-np.sin(angle)*b[:,0]+np.cos(angle)*b[:,1]
        same=x*y>0;v=np.where(same,np.minimum(np.abs(x),np.abs(y)),0)
        result=np.maximum(result,v)
    return result

class Target:
    def __init__(self,tower,kernels,load,mean,phi_step=1.25):
        self.tower=tower;self.kernel=kernels;self.load=load;self.mean=mean
        self.a0,self.a1,self.cls,self.beta,self.meta=tower.coefficients(phi_step)
        self.a0*=load;self.a1*=load;self.active=np.arange(len(self.a0));self.pruned=0
    def _g(self,v):
        k=self.kernel;c=self.cls;b=self.beta
        return np.maximum(k.damage(v,c,b,'My',self.mean),k.damage(-v,c,b,'My',self.mean))
    def point(self,w,return_points=False):
        a=self.a0+self.a1*w;D=self._g(directional_extrema(a))+self.kernel.damage(a[:,2],self.cls,self.beta,'Mz',self.mean)
        i=int(np.argmax(D))
        return (float(D[i]),self.meta[i].tolist(),D) if return_points else float(D[i])
    def bounds(self,wlo,whi,return_points=False):
        a=self.a0+self.a1*wlo;b=self.a0+self.a1*whi
        lowmy=self._g(direction_nearest(a,b));upmy=self._g(np.maximum(directional_extrema(a),directional_extrema(b)))
        lo=np.minimum(a[:,2],b[:,2]);hi=np.maximum(a[:,2],b[:,2]);near=np.clip(0.,lo,hi)
        lowmz=self.kernel.damage(near,self.cls,self.beta,'Mz',self.mean)
        far=np.where(hi<=0,lo,hi);upmz=self.kernel.damage(far,self.cls,self.beta,'Mz',self.mean)
        cross=(lo<0)&(hi>0)
        if np.any(cross):upmz[cross]=np.maximum(upmz[cross],self.kernel.damage(lo[cross],self.cls[cross],self.beta[cross],'Mz',self.mean))
        lower=lowmy+lowmz;upper=upmy+upmz
        return (float(np.max(lower)),float(np.max(upper)),lower,upper) if return_points else (float(np.max(lower)),float(np.max(upper)))
    def prune(self,wlo,whi):
        lo,hi,L,U=self.bounds(wlo,whi,True);keep=U>=lo*(1-1e-13)

        self.pruned=int(np.sum(~keep));self.active=self.active[keep]
        self.a0=self.a0[keep];self.a1=self.a1[keep];self.cls=self.cls[keep];self.beta=self.beta[keep];self.meta=self.meta[keep]
        return lo,hi,len(keep),int(np.sum(keep))
