"""Optional exact improvement for a pair remainder from q=77 or q=63.
Uses a single displaced compact test for each internal pair power j=1,3.
"""
from fractions import Fraction as F
from math import factorial as fac, comb, ceil

def remainder(q):
    assert q in (63,77) and __debug__
    # The angular average on a displaced pair of internal degree j, center 0,
    # with displacement |w|^2=5q/6, gives (3/5)*Pois_q(n-j) Y_n(j,j).
    # The j=1 test is a contraction. For j=3 only two Slaters occur, so
    # the triangle and Cauchy-Schwarz inequalities bound its norm by sqrt(2).
    E=sum(F(q**k,fac(k)) for k in range(201))+2*F(q**201,fac(201))
    assert q*2<202
    cost={1:F(),3:F()}
    for n in range(q,121):
        u=F(-2,3)**(n-3)
        c=comb(n-1,2)
        x=u*F(16-40*(n-1)+25*c,36)
        y=u*F(3,4)
        z2=u*u*F(25*c,48)
        if x>0:
            a,b=0,max(0,z2/x-y)
        else:
            a=n*abs(u)-x
            b=max(0,z2/(x+a)-y)
        assert min(a,b,x+a,y+b)>=0 and (x+a)*(y+b)>=z2
        for j,r in ((1,a),(3,b)):
            w=F(3*q**(n-j),5*fac(n-j))/E
            cost[j]=max(cost[j],r/w)
    tail=F(5*121**2*122**2,24)*F(2,3)**118/(1-F(2,3)*F(122,121)**4)
    return cost[1]+2*cost[3]+tail
if __name__=='__main__':
    for q in (63,77):
        x=remainder(q)
        print(q, float(x),ceil(x*10**15),'units of 1e-15')
