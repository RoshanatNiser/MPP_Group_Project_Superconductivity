"""
Dependencies: numpy, matplotlib. Energies and lengths in units t=a=1.
Undocumented settings: T=0.01, Wannier periodic-cell gauge, grid 128.
"""
import argparse
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

def main(out):
    out.mkdir(parents=True,exist_ok=True)
    def save(n):
        plt.tight_layout(); plt.savefig(out/f'Figure_{n:02}.pdf'); plt.close()
    k=np.linspace(-np.pi,np.pi,1000,endpoint=False); xi=-2*np.cos(k); D=.5; E=np.hypot(xi,D); u=(1+xi/E)/2; v=1-u
    plt.plot(k,xi,':',label='Normal'); plt.plot(k,E,label='+E'); plt.plot(k,-E,label='-E'); plt.xlabel('ka'); plt.ylabel('Energy/t'); plt.legend(); save(1)
    plt.plot(k,u,label='u²'); plt.plot(k,v,label='v²'); plt.xlabel('ka'); plt.legend(); save(2)
    w=np.linspace(-3,3,1200); z=w+.05j; G=(z+.4)/(z*z-.4**2-D**2); F=D/(z*z-.4**2-D**2)
    for y,l in [(G,'G'),(F,'F')]: plt.plot(w,y.real,label='Re '+l); plt.plot(w,y.imag,'--',label='Im '+l)
    plt.xlabel('ω/t'); plt.legend(); save(3)
    z=w[:,None]+.05j; A=-((z+xi)/(z*z-E*E)).imag/np.pi
    plt.pcolormesh(k,w,A,shading='auto'); plt.colorbar(label='A'); plt.xlabel('ka'); plt.ylabel('ω/t'); save(4)
    plt.plot(w,(-1/(z-xi)).imag.mean(axis=1)/np.pi,label='Normal'); plt.plot(w,A.mean(axis=1),label='Paired'); plt.xlabel('ω/t'); plt.ylabel('DOS'); plt.legend(); save(5)
    def h(x,y,gap=1,width=0):
        d=gap/(2*np.sqrt(2)); fx=(1+d)+(1-d)*np.exp(1j*x); fy=(1+d)+(1-d)*np.exp(1j*y)
        H=np.zeros(np.shape(fx)+(3,3),complex); H[...,0,1]=fx.conj(); H[...,1,0]=fx; H[...,0,2]=fy; H[...,2,0]=fy.conj(); H+=(-width/4*(np.cos(x)+np.cos(y)))[...,None,None]*np.eye(3); return H
    path=np.concatenate([np.linspace(a,b,101)[:-1] for a,b in zip([(0,0),(np.pi,np.pi),(np.pi,0)],[(np.pi,np.pi),(np.pi,0),(0,0)])]+[np.array([[0,0]])]); x,y=path.T
    def bands(width=0):
        plt.plot(np.linalg.eigvalsh(h(x,y,width=width))); plt.xticks([0,100,200,300],['Γ','M','X','Γ']); plt.ylabel('Energy/t')
    bands(); save(6)
    q=np.arange(64)*2*np.pi/64; X,Y=np.meshgrid(q,q,indexing='ij'); H=h(X,Y)
    def bdg(H,d):
        B=np.zeros(H.shape[:-2]+(6,6),complex); B[...,:3,:3]=H; B[...,3:,3:]=-H; B[...,:3,3:]=-np.diag(d); B[...,3:,:3]=-np.diag(d); return B
    def solve(U,H,d=None):
        d=np.full(3,.1) if d is None else d.copy()
        for _ in range(2000):
            e,V=np.linalg.eigh(bdg(H,d)); f=.5*(1-np.tanh(e/.02)); new=U*np.real(np.sum(V[...,:3,:]*V[...,3:,:].conj()*f[...,None,:],axis=-1)).mean(axis=(0,1)); err=np.max(abs(new-d)); d=.5*(d+new)
            if err<1e-9: break
        else: print('Warning: gap iteration not converged',U,err)
        return d
    Us=np.linspace(.05,9,91); ds=[]; d=None
    for U in Us: d=solve(U,H,d); ds.append(d)
    plt.plot(Us,ds); plt.legend(['A','B','C']); plt.xlabel('|U|/t'); plt.ylabel('Δ/t'); save(7)
    plt.plot(np.linalg.eigvalsh(bdg(h(x,y),solve(1,H)))); plt.xticks([0,100,200,300],['Γ','M','X','Γ']); plt.ylabel('Energy/t'); save(8)
    q=np.arange(128)*2*np.pi/128; X,Y=np.meshgrid(q,q,indexing='ij'); r=np.fft.fftshift(np.fft.fftfreq(128)*128); R,S=np.meshgrid(r,r,indexing='ij'); gaps=[.25,.5,1,2]; spreads=[]; hops=[]; metrics=[]
    for gap in gaps:
        d=gap/(2*np.sqrt(2)); fx=1+d+(1-d)*np.exp(1j*X); fy=1+d+(1-d)*np.exp(1j*Y); v=np.stack([np.zeros_like(fx),fy,-fx.conj()],axis=-1); norm=np.linalg.norm(v,axis=-1); u=v/norm[...,None]; P=u[..., :,None]*u[...,None,:].conj(); step=2*np.pi/128
        metric=sum(np.sum(abs((np.roll(P,-1,axis=i)-np.roll(P,1,axis=i))/(2*step))**2,axis=(-2,-1))/2 for i in [0,1]); metrics.append(metric.mean())
        W=np.fft.fftshift(np.fft.fft2(u,axes=(0,1))/128**2,axes=(0,1)); p=abs(W)**2; total=p.sum(-1); spreads.append(np.sum(total*((R-(R*total).sum())**2+(S-(S*total).sum())**2))); hops.append(np.sum(p*np.roll(p,1,axis=0)))
        if gap==1: p1=p.copy(); u1=u.copy(); m1=metric.copy()
    fig,ax=plt.subplots(2,3,figsize=(10,6));
    for a,p,l in zip(ax[0],[p1[...,1],p1[...,2],p1.sum(-1)],['B','C','Total']): a.imshow(np.log10(np.maximum(p[56:72,56:72],1e-12)).T,origin='lower'); a.set_title(l)
    ax[1,0].plot(gaps,spreads,'o-'); ax[1,0].set_title('Wannier spread'); ax[1,1].plot(gaps,hops,'o-'); ax[1,1].set_title('Pair hopping / |U|'); ax[1,2].axis('off'); save(9)
    fig,ax=plt.subplots(2,3,figsize=(10,6));
    for a,p,l in zip(ax[0],[abs(u1[...,1])**2,abs(u1[...,2])**2,m1],['B weight','C weight','Trace metric']): fig.colorbar(a.imshow(p.T,origin='lower',extent=(0,2*np.pi,0,2*np.pi)),ax=a); a.set_title(l)
    ax[1,0].plot(gaps,metrics,'o-'); ax[1,0].set_title('Integrated metric'); ax[1,1].plot(gaps,spreads,'o-',label='Spread'); ax[1,1].plot(gaps,metrics,'o-',label='Metric'); ax[1,1].legend(); ax[1,2].axis('off'); save(10)
    bands(.4); plt.title('Finite bandwidth w/t=0.4'); save(11)
if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('--output',type=Path,default=Path('figures')); main(p.parse_args().output)

