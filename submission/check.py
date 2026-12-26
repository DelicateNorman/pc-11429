"""Independent high-precision path checks. Uses mpmath."""
from mpmath import mp
mp.dps=62
one=mp.mpf(1)
half=one/2
def dot(a,b):return a[0]*b[0]+a[1]*b[1]
def mul(a,t):return (a[0]*t,a[1]*t)
def sub(a,b):return (a[0]-b[0],a[1]-b[1])
def length(a):return mp.sqrt(dot(a,a))
def unit(a):return mul(a,one/length(a))
def cross(a,b):return a[0]*b[1]-a[1]*b[0]
def fmt(x):return mp.nstr(x,18)
def solve(a,b):
    # Symmetric tridiagonal inversion. a = (diagonal,off-diagonal).
    d,e=a
    d=d[:];b=b[:]
    for i in range(1,len(d)):
        c=e[i-1]/d[i-1]
        d[i]-=c*e[i-1]
        b[i]-=c*b[i-1]
    b[-1]/=d[-1]
    for i in range(len(d)-2,-1,-1):
        b[i]=(b[i]-e[i]*b[i+1])/d[i]
    return b

def path(g,k,N,u,t):
    # Center the common gate at x=0. Alternate the actual reflection
    # points on the right/left disks. Eliminate all intermediate gates.
    r=k*g
    x=[(0,g*u)]+[None]*N+[(0,g*t)]
    ang=[mp.mpf(0)]*N
    for _ in range(14):
        vel=[];acc=[]
        for i,z in enumerate(ang):
            c,s=mp.cos(z),mp.sin(z);sgn=(-1)**i
            x[i+1]=(sgn*(half-r*c),r*s)
            vel.append((sgn*r*s,r*c));acc.append((sgn*r*c,-r*s))
        dif=[sub(b,a) for a,b in zip(x,x[1:])]
        V=list(map(unit,dif))
        h=list(map(length,dif))
        dev=[sub(a,b) for a,b in zip(V,V[1:])]
        grad=[dot(a,b) for a,b in zip(vel,dev)]
        if max(map(abs,grad))<mp.mpf('1e-55'):break
        diag=[dot(acc[i],dev[i])+sum(cross(vel[i],V[j])**2/h[j] for j in [i,i+1]) for i in range(N)]
        off=[-cross(vel[i],V[i+1])*cross(vel[i+1],V[i+1])/h[i+1] for i in range(N-1)]
        step=solve((diag,off),grad)
        ang=[a-b for a,b in zip(ang,step)]
    else:raise ArithmeticError("path convergence")
    for i in range(N):
        normal=unit(sub(x[i+1],((-1)**i*half,0)))
        out=sub(V[i],mul(normal,2*dot(normal,V[i])))
        assert length(sub(out,V[i+1]))<mp.mpf('1e-48')
        assert abs(x[i+1][1])<g and dot(normal,V[i])<0
    return V[0][1]/g

def tangent(g,k):
    # The diagonal turn reflects at (kg/sqrt(2),kg/sqrt(2)).
    a=k/mp.sqrt(2)
    d=half-a*g
    C=1-((half-g)/d)**2
    m=C/(1+mp.sqrt(1-C*C))
    u=a+d*m/g
    p=m/(g*mp.sqrt(1+m*m))
    return u,p

def critical(g,N=20):
    def residual(k):
        u,p=tangent(g,k)
        return p-path(g,k,N,u,0)
    return mp.findroot(residual,(mp.mpf('2.79'),mp.mpf('2.84')),tol=mp.mpf('1e-50'))

def reverse(g,k,u,p):
    # Backtrace a turn in cell coordinates with the disk at the origin.
    R=half-g
    z=(half,g*u);v=(-mp.sqrt(1-(g*p)**2),-g*p)
    O=(half,half)
    t=-dot(v,z)-mp.sqrt((k*g)**2-cross(v,z)**2)
    P=sub(z,mul(v,-t));n=unit(P)
    w=sub(v,mul(n,2*dot(n,v)))
    s=(half-P[1])/w[1]
    assert 0<dot(v,sub(O,z))<t and 0<dot(w,sub(O,P))<s
    return (P[0]+s*w[0])/g,abs(cross(v,sub(O,z)))-R,abs(cross(w,sub(O,P)))-R

def boundary(g,k):
    sig,p=tangent(g,k)
    v,e,n=reverse(g,k,sig,p)
    assert max(abs(sig-v),abs(e),abs(n))<mp.mpf('1e-56')
    # Increasing p clears the east leg but blocks the north leg.
    for sign in [-1,1]:
        _,e,n=reverse(g,k,sig,p+sign*mp.mpf('1e-10'))
        assert e*sign>0 and n*sign<0
    return sig,p

if __name__=="__main__":
    for i in (3,4,5):
        g=mp.mpf(10)**(-i)
        k=critical(g,14)
        slope=(k-2*mp.sqrt(2))/g
        assert abs(slope-(4-6*mp.sqrt(2)))<30*g
        print("g",fmt(g),"slope",fmt(slope))
    g=mp.mpf('0.01')
    k=critical(g)
    sig,p=boundary(g,k)
    print("critical k",fmt(k),"gate",fmt(sig),"p",fmt(p))

def masses(g,k,N,nquad):
    # Numerical integration directly in incoming height-velocity
    # coordinates. Locate the two grazing seams by ray intersections.
    sig,p=tangent(g,k)
    lam=(1-mp.sqrt(1-2*k*g))/(1+mp.sqrt(1-2*k*g))
    halfwidth=lam**(N-1)
    def find(f,a,dx):
        return mp.findroot(f,(a-dx,a),tol=mp.mpf('1e-49'))
    lower=lambda u:path(g,k,N,u,-1)
    upper=lambda u:path(g,k,N,u,1)
    def north(u):
        return find(lambda b:reverse(g,k,u,b)[2],p,halfwidth/g)
    def east(u):
        return -mp.sqrt(1-((half-g)/(half-g*u))**2)/g
    u0=find(lambda u:reverse(g,k,u,lower(u))[2],sig,halfwidth)
    u1=find(lambda u:reverse(g,k,u,lower(u))[1],sig,halfwidth)
    assert u0<u1<sig
    x,w=mp.gauss_quadrature(nquad,'legendre')
    def integral(f,a,b):
        return sum(w[i]*f((a+b)/2+(b-a)/2*x[i]) for i in range(nquad))*(b-a)/2
    def span(u,side):
        a=lower(u);b=north(u);c=east(u);d=upper(u)
        assert max(a,c)<b<d and (c<a)==(side==0)
        for t in (one/5,4*one/5):
            v,e,n=reverse(g,k,u,t*b+(1-t)*max(a,c))
            assert -1<v<1 and e>0 and n>0
        return b-max(a,c)
    pref=integral(lambda u:span(u,0),u0,u1)+integral(lambda u:span(u,1),u1,sig)
    # Slice both angular boundaries for the ungated restart integral.
    free=integral(lambda u:upper(u)-lower(u),-one,one)
    return free,pref

if __name__=="__main__":
    lam=(1-mp.sqrt(1-2*k*g))/(1+mp.sqrt(1-2*k*g))
    print("predicted",fmt(lam),fmt(lam**2))
    prev=None
    for N in (5,6,7,8):
        M=masses(g,k,N,12)
        if N==5:
            other=masses(g,k,N,8)
            assert max(abs(x/y-1) for x,y in zip(M,other))<mp.mpf('1e-16')
        if prev:
            a,b=[x/y for x,y in zip(M,prev)]
            print("from N",N-1,"restart",fmt(a),"prefix",fmt(b))
        prev=M
    assert abs(a/lam-1)<mp.mpf('1e-8') and abs(b/lam**2-1)<mp.mpf('1e-8')
    assert abs(a-b)>lam/2
