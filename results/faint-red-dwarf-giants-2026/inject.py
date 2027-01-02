import numpy as np
def transit(t,P,t0,k,aR,b,u=(0.25,0.35)):
  """small-planet quadratic-LD transit, fractional deficit"""
  ph=((t-t0)/P+0.5)%1-0.5; th=2*np.pi*ph; inc=np.arccos(min(b/aR,1)); z=aR*np.sqrt(np.sin(th)**2+(np.cos(inc)*np.cos(th))**2); z=np.where(np.cos(th)>0,z,9.)
  A=np.zeros_like(z); ins=z<=1-k; A[ins]=1.; e=(z>1-k)&(z<1+k)
  if e.any():
    q=z[e]; k0=np.arccos(np.clip((k*k+q*q-1)/(2*k*q),-1,1)); k1=np.arccos(np.clip((1-k*k+q*q)/(2*q),-1,1))
    A[e]=(k*k*k0+k1-0.5*np.sqrt(np.maximum(4*q*q-(1+q*q-k*k)**2,0)))/np.pi/k**2
  mu=np.sqrt(np.clip(1-np.minimum(z,0.995)**2,0,1)); I=(1-u[0]*(1-mu)-u[1]*(1-mu)**2)/(1-u[0]/3-u[1]/6)
  return k*k*A*I
def hook(P,t0,rp,R,M,b):
  aR=4.2083*(P**2*M/R**3)**(1/3.); k=rp*0.009168/R
  def f(t,dt):
    o=np.linspace(-.5,.5,5)*dt*0.9 if dt>0.004 else [0.]
    return -np.mean([transit(t+x,P,t0,k,aR,b) for x in o],0)
  return f
