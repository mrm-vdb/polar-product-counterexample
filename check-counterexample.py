"""Exact final comparison and moment integrations for counterexample.md. Python 3."""
from fractions import Fraction as F
from math import comb, factorial

def beta(m, n):
    """Integral of y^m (1-y)^n on [0,1] for nonnegative integers."""
    return F(factorial(m)*factorial(n), factorial(m+n+1))

def ratio(m, n, k, t):
    """Change in the integral of y^m (1-y)^n from k widened factors."""
    return sum(comb(k,j)*t**j*beta(m+j,n-j) for j in range(k+1))/beta(m,n)

def check():
    delta=F(1,10**12)
    t=delta**2
    assert 0<4*delta<1
    v=ratio(0,7,1,t)
    first=ratio(0,9,3,t)
    other=ratio(0,9,1,t)
    last=ratio(2,7,1,t)
    assert (v,first,other,last)==(1+t/7,1+t/3+t*t/12+t**3/84,1+t/9,1+3*t/7)
    # P = cube_7 (+)_1 interval, Q = cross_7 x interval.
    px=beta(0,9)/(3*beta(0,7))
    py=beta(2,7)/beta(0,7)
    qx=F(2,8*9)
    qy=F(1,3)
    assert (px,py)==(F(4,15),F(1,45))
    assert px*qx==py*qy==F(1,3)*F(2,9*10)
    assert F(2**8,8)*F(2**8,factorial(7))==F(4**8,factorial(8))
    # Missing volumes relative to P,Q. All coordinates in both are bounded by 1,
    # including after the widening since 1-(1-t)y <= 1 on [0,1].
    p_loss=8*comb(6,4)*t*(t/delta)**4
    q_loss=comb(6,3)*F(factorial(7),factorial(4))*t*delta**3
    assert p_loss==120*t**3 and q_loss==4200*t*delta**3
    a=45*p_loss
    b=36*q_loss
    assert min(first,other,last)>a and b<1
    lower=(first-a)*(other-a)**6*(last-a)*(1-b)**8/v**10
    scaled=(lower-1)/t**2
    assert F(9,10000)<scaled<F(1,1000)
    print("PASS. Exact lower bound for the sixteenth-power ratio exceeds 1 + 9*10^-52.")
    print("The scaled excess of that lower bound lies strictly between 9/10000 and 1/1000.")

    # Second witness from Section 6, using independent parameters and sharper losses.
    t,delta=F(1,10**9),F(1,500000)
    slope=delta/(1-4*delta)
    v=ratio(0,7,1,t)
    first=ratio(0,9,3,t)
    other=ratio(0,9,1,t)
    last=ratio(2,7,1,t)
    p_loss=8*comb(6,4)*beta(5,2)*t**5/(factorial(5)*slope**4)
    assert p_loss==t**5/(168*slope**4)
    q_loss=comb(6,3)*factorial(3)*t*slope**3
    a,b=45*p_loss,36*q_loss
    assert min(first,other,last)>a and b<1
    lower=(first-a)*(other-a)**6*(last-a)*(1-b)**8/v**10
    assert lower>1+F(5,10**22)
    assert lower>(1+F(3,10**23))**16
    print("PASS. Second witness exceeds the conjectured product bound by a factor greater than 1 + 3*10^-23.")

if __name__=="__main__":
    check()
