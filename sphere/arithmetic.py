"""Rational checks of the transfer budget and coverage of the example logs.
This checks numerical inequalities in the note. The operator arguments are analytic.
"""
from fractions import Fraction as Q
from math import factorial, comb
from pathlib import Path
import json
import sys

if not __debug__:
    raise RuntimeError("Keep assertions enabled")
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'planar'))
from coherent_tail import remainder
read=lambda name:json.loads((base.parent/'planar'/name).read_text())
signed=read('ledger13.json')
data=read('optimal-m3.json')
W=list(map(Q,data['h']))
d=Q(sum(signed['D']),signed['den'])
R1=Q(32*34**3,3**34)/(1-Q(35**3,3*34**3))
R2=remainder(77)
assert R1==Q(data['R1']) and R2==Q(data['R2'])
assert R1+R2<Q('4.827743e-9')
gap=Q('0.017733')-d-Q(4,3)*sum(W)-R1-R2
target=Q('0.021973974496')
assert gap==Q(data['gap']) and gap>target
print("Pre-curvature lower bound in units of 1e-15, rounded down",gap*10**15//1)

# Pages 5-8. Norm bounds from inputs.py are hypotheses here.
assert 2*500*101**2<11*10**6
assert 4*19*8*318<10**6
assert 10**6*10**11+10**6+3*40**4*10**7<2*10**17
assert 5*39**2<8000 and 20000+39*1000+8000<10**5
trace=40*(2*20*10**5+4*10**4+20*100)
union=20**2*(2*10**4+2*2*10**4)
assert trace<2*10**8 and trace+union<10**9
assert Q(1,50)-Q(20*10**4,10**9)>Q(1,100)
assert 3*40*3*Q(40**3,6)*10**11<10**18

# Pages 9-10. The geometric prefactor and base tests are squared or powered.
theta=Q(249,250)
assert Q(11,9)*Q(67,100)<Q(5,6)
assert 36*Q(6,5)**5<4**4 and Q(5,6)<theta**40
assert (Q(1,16)+Q(1,31000))**2<Q(4,1000)
assert max(4*800*3*2,96*256)<30000
assert 30000*factorial(4)/(1-theta)**5<10**18
head_loss=3*10**18
assert 2*10**17+10**18+10**18+10**15<head_loss

# Pages 11-14. Packet weights, conditioning and sixth moments use inputs.py.
assert 77*44*10**6<4*10**9
assert 666*Q(6,1000)<5
assert 5*(2*2*11*10**6+1000)<10**9
tracepair=lambda lo,hi:sum(Q(5*(n+1)**2,12) for n in range(lo,hi+1))
assert tracepair(7,76)<10**5
pair_loss=3*10**17
assert (2*20*4*10**10+2*20*4*10**9+10**9)*10**5+10**6<pair_loss
assert 2*(5*500+1000)<10**4
assert 32**2*factorial(2)*factorial(10)*Q(3,2)**12<10**12
poly_loss=10**4*10**6*3*10**7
binomial_loss=154*10**15
assert tracepair(77,120)*10**11<10**17
assert 10**17*R2<10**10
loss=head_loss+pair_loss+poly_loss+binomial_loss+10**10
assert loss<10**19
print("Sum of displayed losses multiplied by L, using rounded allowances",loss)

# Page 15
assert 48*2*2/(1-theta)**3==3*10**9
assert 1-3*10**9>=target-Q(10**19,10**9)
assert -2*1000**2>=target-Q(10**19,1000)
assert target-Q(10**19,10**22)>Q(1,50)
print("Large-flux numerical implication verified for L >= 10^22")

def rows(file,K,end):
    lines=(base/'small'/file).read_text().splitlines()
    assert lines[0].startswith(f'Testing {K} H^2')
    assert lines[-2].startswith('PASS') and f'exceeds 1/{K}.' in lines[-1]
    vals=[tuple(map(int,t.split())) for t in lines[2:-2]]
    assert [(L,N) for L,N,*_ in vals]==[(L,N) for L in range(2,end+1) for N in range(3,L+2)]
    assert all(n==r+k and 0<r<=n<=comb(L+1,N) for L,N,n,r,k in vals)
    return vals
z=rows('small_flux.log',50,17)
assert z==rows('third.log',3,17)
assert [v for v in z if v[0]<=12]==rows('charpoly.log',50,12)
assert (len(z),sum(v[2] for v in z),sum(v[3] for v in z))==(136,20457,17509)
print("Coverage of recorded low-flux logs agrees, 136 blocks for each congruence run")
