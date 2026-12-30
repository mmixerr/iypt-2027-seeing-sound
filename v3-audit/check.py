"""V3, Python 3.9+. No dependencies. stdout is CSV, checks go to stderr."""
import csv, sys
from math import pi, sin, cos, radians, atan, degrees, sqrt, fsum
from cmath import exp

# V2 response.csv, 172.06 Hz, peak complex displacements in mm
A = (-0.5874391912864916-0.9398183155996596j,0.5953510338104561-0.5422678261559695j)
B = (-0.433206188746479-1.941129159538518j,0.07112192969661676-1.3874671404778085j)
def verify_csv(path):
    with open(path,encoding='utf-8-sig',newline='') as f:
        rows={r['case']:r for r in csv.DictReader(f) if float(r['f_Hz'])==172.06}
    for key,(x,y) in [('A',A),('B',B),('B90',B[::-1])]:
        r=rows[key]
        for k,z in zip('XY',(x,y)):
            assert abs(complex(float(r[k+'re_mm']),float(r[k+'im_mm']))-z)<1e-12
        assert abs(area(x,y)-float(r['signed_area_mm2']))<1e-12

def spot(i,p,q,L=1.2):
    # incident vector minus twice its projection on (p,q,1)
    s,c=sin(i),cos(i)
    t=2*(s*p-c)/(1+p*p+q*q)
    x,y,z=s-t*p,-t*q,-c-t
    return L*(c*x-s*z)/(s*x+c*z), L*y/(s*x+c*z)

def root(m,a,b,N):
    ts=[pi*(k+.5)/N for k in range(N)]
    def J(x):
        return fsum(cos(m*t-x*sin(t)) for t in ts)/N
    assert J(a)*J(b)<0
    for _ in range(50):
        mid=(a+b)/2
        if J(mid)*J(a)>0: a=mid
        else: b=mid
    return (a+b)/2

def area(x,y):
    return pi*(x*y.conjugate()).imag

def rotated(theta,delta):
    c,s=cos(radians(theta)),sin(radians(theta))
    v=exp(1j*radians(delta))
    a,b=B[0]*(c+s*v),B[1]*(-s+c*v)
    return c*a-s*b,s*a+c*b

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Run without -O')
    if len(sys.argv)>1: verify_csv(sys.argv[1])
    log=lambda *args:print(*args,file=sys.stderr)
    for m,a,b,ref in [(0,2,3,2.4048255577),(1,3,4,3.8317059702),
                      (2,5,5.3,5.1356223018),(0,5.3,6,5.5200781103)]:
        u=root(m,a,b,64)
        v=root(m,a,b,128)
        assert abs(u-v)<1e-12 and abs(v-ref)<1e-10
        log('m,root,Hz,64-128',m,v,v*sqrt(40/.20)/(2*pi*.05),u-v)
    for deg in (0,30,60):
        i=radians(deg)
        for h in (1e-4,1e-5):
            for j,g in enumerate((2.4,2.4*cos(i))):
                plus,minus=[spot(i,p*(1-j),p*j) for p in (h,-h)]
                for k in (0,1):
                    assert abs((plus[k]-minus[k])/(2*h)-(g if j==k else 0))<1e-7
        log('angle, mm for separate 1 mrad tilts',deg,spot(i,.001,0)[0]*1000,spot(i,0,.001)[1]*1000)
    H=B[0]*B[1].conjugate()
    log('critical phase deg',degrees(atan(abs(H.imag/H.real))))
    w=csv.writer(sys.stdout,lineterminator='\n')
    w.writerow(['phase_deg','orientation_deg','A_mm2','B_mm2','B_i60_mm2'])
    for d in (0,20):
        for t in (0,45,90,135,180):
            x,y=rotated(t,d)
            S=area(x,y)
            pred=pi*(H.imag*cos(radians(d))*cos(radians(2*t))-H.real*sin(radians(d)))
            assert abs(pred-S)<1e-12
            # independent polygon integration of one orbit
            n=4096
            points=[((x*z).real,(y*z).real) for z in (exp(2j*pi*k/n) for k in range(n))]
            poly=fsum(a*e-b*c for (a,b),(c,e) in zip(points,points[1:]+points[:1]))/2
            assert abs(poly-S)<2e-6
            w.writerow([d,t,*['%.8f'%v for v in (area(A[0],A[1]*exp(1j*radians(d))),S,area(x,y*cos(pi/3)))]])
    log('PASS', 'including V2 CSV' if len(sys.argv)>1 else 'embedded inputs')
