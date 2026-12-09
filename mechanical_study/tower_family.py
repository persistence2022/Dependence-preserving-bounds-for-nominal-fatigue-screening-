import numpy as np
from tower_core import Tower,scaled_solve,Kernels,directional_extrema

def to_coefficients(t,forces,step=1.25):
    phi=np.deg2rad(np.arange(0,360,step));out=np.zeros((t.ne,2,len(phi),forces.shape[-1]))
    for e,el in enumerate(t.elements):
        for end in [0,1]:
            f=forces[e,6*end+np.array([0,4,5])]
            out[e,end]=(2*end-1)*(f[0]/el['A']+np.sin(phi)[:,None]*f[1]/el['W']-np.cos(phi)[:,None]*f[2]/el['W'])
    return out.reshape(-1,forces.shape[-1])

class FamilyTower(Tower):
    def __init__(self,inputs):
        super().__init__(inputs)
        self.ports=[];P=[];ds=[];heights=[]
        for e,row in enumerate(self.mem):
            if int(row['MemberClass'])!=3:continue
            ni=int(row['NodeI'])-1;nj=int(row['NodeJ'])-1
            if min(self.nodes[ni,2],self.nodes[nj,2])>=self.p['Hlattice_mm']-1e-6:continue
            end=int(np.linalg.norm(self.nodes[nj,:2])>np.linalg.norm(self.nodes[ni,:2]));r=6*end+5
            el=self.elements[e];pg=np.zeros(self.nd);pg[el['ix']]=el['T'].T@el['k'][:,r]
            self.ports.append((e,r,ni if end==0 else nj));P.append(self.C.T@pg);ds.append(el['k'][r,r]);heights.append(self.nodes[ni if end==0 else nj,2])
        assert len(self.ports)==56
        levels,counts=np.unique(np.round(heights,8),return_counts=True);assert len(levels)==7 and np.all(counts==8)
        self.P=np.array(P).T;self.ds=np.array(ds);self.Bp=self.P/np.sqrt(self.ds)
        self.Z=scaled_solve(self.K,self.Bp);self.Cp=self.Bp.T@self.Z;self.Cp=(self.Cp+self.Cp.T)/2
        self.mu,self.Q=np.linalg.eigh(self.Cp);self.B3=self.Bp.T@self.u0;self.QB=self.Q.T@self.B3
        self.port_residue=self.recover_many(self.Z,-np.diag(1/np.sqrt(self.ds)))
        self.h=to_coefficients(self,self.port_residue);self.hq=self.h@self.Q;self.hnorm=np.linalg.norm(self.h,axis=1)
        self.a0=to_coefficients(self,self.f0)
        _,_,self.cls,self.beta,self.meta=self.coefficients()
    def recover_many(self,q,delta):
        u=self.C@q;out=np.zeros((self.ne,12,q.shape[1]));extra={e:(r,j) for j,(e,r,n) in enumerate(self.ports)}
        assert len(extra)==len(self.ports),'This implementation requires one selected ordinary port per source beam'
        for e,el in enumerate(self.elements):
            v=el['T']@u[el['ix']]
            if e in extra:
                r,j=extra[e];v[r]+=delta[j]
            out[e]=el['k']@v
        return out
    def family_analytic(self,theta):
        v=self.Q@(self.QB/(1+theta-self.mu[:,None]));q=self.u0+self.Z@v;delta=-v/np.sqrt(self.ds)[:,None]
        return q,delta,self.recover_many(q,delta)
    def family_direct(self,theta,augmented=False):
        if augmented:
            A=np.block([[self.K,self.P],[self.P.T,np.diag(self.ds*(1+theta))]])
            q=scaled_solve(A,np.vstack([self.F,np.zeros((56,3))]));delta=q[len(self.K):];q=q[:len(self.K)]
        else:
            A=self.K-self.Bp@self.Bp.T/(1+theta);q=scaled_solve(A,self.F)
            delta=-(self.P.T@q)/(self.ds[:,None]*(1+theta))
        return q,delta,self.recover_many(q,delta)
    def coeff(self,theta):return self.a0+self.hq@(self.QB/(1+theta-self.mu[:,None]))

class FamilyTarget:
    def __init__(self,tower,kernel,load,mean):
        self.t=tower;self.kernel=kernel;self.load=load;self.mean=mean
        self.a0=tower.a0*load;self.hq=tower.hq;self.hnorm=tower.hnorm;self.B3=tower.B3*load;self.QB=tower.QB*load
        self.cls=tower.cls;self.beta=tower.beta;self.meta=tower.meta;self.ids=np.arange(len(self.a0))
        phi=np.deg2rad(np.arange(0,180,5));self.dirs=np.vstack([-np.sin(phi),np.cos(phi),np.zeros(len(phi))]).T
        self.dirs=np.vstack([self.dirs,[0.,0.,1.]])
    def g(self,v):
        return np.maximum(self.kernel.damage(v,self.cls,self.beta,'My',self.mean),self.kernel.damage(-v,self.cls,self.beta,'My',self.mean))
    def point(self,theta,detail=False):
        a=self.a0+self.hq@(self.QB/(1+theta-self.t.mu[:,None]))
        D=self.g(directional_extrema(a))+self.kernel.damage(a[:,2],self.cls,self.beta,'Mz',self.mean)
        i=int(np.argmax(D));return (float(D[i]),self.meta[i].tolist()) if detail else float(D[i])
    def coefficient_intervals(self,lo,hi):
        mu=self.t.mu;rl=1/(1+lo-mu);rh=1/(1+hi-mu);dif=rl-rh
        av=self.a0+self.hq@(((rl+rh)/2)[:,None]*self.QB)
        hv=np.sqrt(np.maximum((self.hq*self.hq)@dif,0.))
        qbdir=self.QB@self.dirs.T
        bv=np.sqrt(np.maximum(np.sum(qbdir*qbdir*dif[:,None],axis=0),0.))
        center=av@self.dirs.T;rad=.5*hv[:,None]*bv[None,:];lower=center-rad;upper=center+rad
        mid=(lo+hi)/2;half=(hi-lo)/2;rm=1/(1+mid-mu)
        amid=(self.a0+self.hq@(rm[:,None]*self.QB))@self.dirs.T
        derivative=(-self.hq@((rm*rm)[:,None]*self.QB))@self.dirs.T
        nb=np.linalg.norm(self.B3@self.dirs.T,axis=0)
        bound=self.hnorm[:,None]*nb[None,:]/(1+lo-max(mu))**3
        taylor=np.abs(derivative)*half+bound*half*half
        lower=np.maximum(lower,amid-taylor);upper=np.minimum(upper,amid+taylor)
        increasing=derivative-2*bound*half>=0;decreasing=derivative+2*bound*half<=0
        al=(self.a0+self.hq@(rl[:,None]*self.QB))@self.dirs.T
        ah=(self.a0+self.hq@(rh[:,None]*self.QB))@self.dirs.T
        monotone=increasing|decreasing
        lower=np.where(monotone,np.minimum(al,ah),lower);upper=np.where(monotone,np.maximum(al,ah),upper)
        return lower,upper
    def bounds(self,lo,hi,detail=False):
        lower,upper=self.coefficient_intervals(lo,hi)
        near=np.where(lower[:,:36]*upper[:,:36]>0,np.minimum(np.abs(lower[:,:36]),np.abs(upper[:,:36])),0)
        far=np.maximum(np.abs(lower[:,:36]),np.abs(upper[:,:36]))
        lmy=self.g(np.max(near,axis=1));umy=self.g(np.max(far,axis=1))
        l=lower[:,36];u=upper[:,36];n=np.clip(0,l,u);f=np.where(u<=0,l,u)
        lmz=self.kernel.damage(n,self.cls,self.beta,'Mz',self.mean);umz=self.kernel.damage(f,self.cls,self.beta,'Mz',self.mean)
        cross=(l<0)&(u>0)
        if np.any(cross):umz[cross]=np.maximum(umz[cross],self.kernel.damage(l[cross],self.cls[cross],self.beta[cross],'Mz',self.mean))
        L=lmy+lmz;U=umy+umz
        return (float(np.max(L)),float(np.max(U)),L,U) if detail else (float(np.max(L)),float(np.max(U)))
    def prune(self,lo,hi):
        L,U,l,u=self.bounds(lo,hi,True);keep=u>=L*(1-1e-13);n=len(keep)
        for name in ['a0','hq','hnorm','cls','beta','meta','ids']:setattr(self,name,getattr(self,name)[keep])
        return L,U,n,int(np.sum(keep))
