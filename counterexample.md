# An unconditional counterexample in dimension eight to the proposed upper bound for the product of two isotropic constants

The target is the **second assertion** of [Li, Wan and Zhang, *Volume inequalities and matrix Mahler conjectures for inertia ellipsoids*, Conjecture 3, p. 37](https://arxiv.org/pdf/2612.28784#page=37). This does not refute their matrix inertia Mahler conjecture or the ordinary volume product inequality.

For a convex body $A$ in $\mathbb R^n$ let $U_A$ be uniform on $A$ and put
$$
 L_A=(\det\operatorname{Cov}U_A)^{1/(2n)}|A|^{-1/n},\qquad
 A^\circ=\{z:z\cdot x\le1\ \text{for all }x\in A\}.
$$
Write $C_n=[-1,1]^n$ and $B_1^n=\{x:\sum_i |x_i|\le1\}$.

**Theorem.** There is an unconditional polytope $K\subset\mathbb R^8$ with
$$
 \boxed{L_KL_{K^\circ}>L_{C_8}L_{B_1^8}.}
$$
In fact the proposed inequality fails arbitrarily close to a Hanner polytope. The proof uses only elementary integrals. The numerical size of the strict inequality is small because the parameters below were chosen for simple rigorous estimates. A [short exact rational check](check-counterexample.py) verifies the arithmetic independently of floating point.

## 1. The polytope

Use coordinates $(x_1,\ldots,x_7,y)$. Put $s=|y|$. For $0<t<1/16$, let $H_t$ be given by
$$
 |x_1|+(1-t)s\le1,\qquad |x_i|+s\le1\quad(2\le i\le7).
$$
Set $P=H_0=C_7\oplus_1[-1,1]$ and $Q=P^\circ=B_1^7\times[-1,1]$. For $\delta=\sqrt t$ define $K_t$ by the seven inequalities for $H_t$ and the following fifteen additional inequalities:
$$
 \boxed{(1-4\delta)|x_1|+\delta\sum_{i\in S}|x_i|+s\le1
 \qquad(S\subset\{2,\ldots,7\},\ |S|=4).}                       \tag{1}
$$
They preserve sign symmetry in every coordinate. As the coefficients on the absolute $x_i$ sum to one, $P\subset K_t\subset H_t$ and $K_t^\circ\subset Q$. We will prove the strict inequality for all sufficiently small $t>0$. One explicit choice is $t=10^{-24}$, $\delta=10^{-12}$.

The idea is to widen each box section of $P$ symmetrically in the first coordinate. This increases the isotropic constant to second order. The extra constraints affect a much smaller volume but keep almost all of the original polar. This difference in orders makes the product increase.

## 2. A reference pair and the second-order gain

For unconditional $A\subset\mathbb R^8$ write $M_i(A)=\int_A z_i^2\,dz$ for its raw second moments. The covariance is diagonal and
$$
 L_A^{16}=\frac{\prod_{i=1}^8 M_i(A)}{|A|^{10}}.                 \tag{2}
$$
Here $|P|=2^8/8$, $|Q|=2^8/7!$, and therefore $|P||Q|=4^8/8!$. Their coordinate variances are
$$
 \begin{array}{c|cc}
     &1\le i\le7 &i=8\\\hline
 P&4/15&1/45\\
 Q&1/36&1/3 .
 \end{array}
$$
Indeed, the section of $P$ at $s$ is $(1-s)C_7$ and the density of $s$ under uniform probability is $8(1-s)^7$. The coordinate variance of the uniform law on $B_1^m$ is $2/((m+1)(m+2))$ by simplex integration. Both products of corresponding entries in the table are $1/135$, precisely the product for the cube and cross-polytope in dimension eight. Hence
$$
 L_P L_Q=L_{C_8}L_{B_1^8}.                                       \tag{3}
$$

The section of $H_t$ at $s$ has half-width $1-s+ts$ in the first coordinate, and $1-s$ in all six other coordinates. Thus the volume and moment ratios to $P$ are
$$
 \begin{aligned}
 v&=|H_t|/|P|=1+t/7,\\
 m_1&=M_1(H_t)/M_1(P)=1+t/3+t^2/12+t^3/84,\\
 m_2&=M_i(H_t)/M_i(P)=1+t/9\quad(2\le i\le7),\\
 m_8&=M_8(H_t)/M_8(P)=1+3t/7 .
 \end{aligned}                                                    \tag{4}
$$
For instance the integrand for $m_1$ is $(1-s+ts)^3(1-s)^6$ divided after integration by $\int_0^1(1-s)^9ds$. Every entry follows from $\int_0^1s^j(1-s)^k ds=j!k!/(j+k+1)!$. From (2),
$$
 \log\frac{L_{H_t}^{16}}{L_P^{16}}
 =\log(m_1m_2^6 m_8/v^{10})
 =\left(\frac1{98}-\frac1{108}\right)t^2+O(t^3)
 =\frac5{5292}t^2+O(t^3).                                      \tag{5}
$$
The linear term vanishes. The sign of this quadratic coefficient is essential.

## 3. What the extra constraints remove

We show
$$
 p_*=\frac{|H_t\setminus K_t|}{|P|}\le120t^3,\qquad
 q_*=\frac{|Q\setminus K_t^\circ|}{|Q|}\le4200t^{5/2}.            \tag{6}
$$
First, a point removed by the constraint for $S$ must have $e=|x_1|-(1-s)>0$, with $e\le ts\le t$. For $i\ge2$ write $d_i=1-s-|x_i|\ge0$. Violation gives
$\delta\sum_{i\in S}d_i<(1-4\delta)e\le t$.
So the absolute first coordinate lies in an interval of length at most $t$, and each of the four selected absolute coordinates lies in an interval of length at most $t/\delta$. All remaining absolute coordinates lie in $[0,1]$. Integrate in one orthant, sum over the fifteen choices and divide by $|P|/2^8=1/8$ to get $p_*\le120t(t/\delta)^4$.

For the polar let $(u,b)\in Q$, so $\sum |u_i|\le1$ and $|b|\le1$. If $|b|\le1-t$, it belongs to $H_t^\circ\subset K_t^\circ$ since $\max_i|x_i|\le1-(1-t)s$ on $H_t$. Next assume four coordinates $|u_i|$ with $i\in S\subset\{2,\ldots,7\}$ are at least $\delta$. Then $\lambda=|u_1|/(1-4\delta)$ lies in $[0,1]$. Use $\lambda$ times (1) together with $|x_i|\le1-s$ on the other nonnegative residual coefficients $|u_i|-\lambda\delta\mathbf1_{\{i\in S\}}$, $i\ge2$. This gives
$$
 \sum_{i=1}^7 |u_i||x_i|\le(1-s)\left(\lambda+\sum_{i=2}^7 |u_i|-4\lambda\delta\right)
 =(1-s)\sum_{i=1}^7 |u_i|\le1-s .
$$
Thus the point is again in $K_t^\circ$. Outside the polar we must have $|b|>1-t$ and at least three of the six indicated coordinates smaller than $\delta$ in absolute value. Under uniform probability on $Q$ the former has probability $t$, independent of $u$. In the positive-orthant simplex for $u$, the probability that a given triple is smaller than $\delta$ is at most $\delta^3(7!/4!)$, by integrating out the remaining four coordinates. The union bound over $\binom63=20$ triples proves the second estimate of (6).

## 4. Conclusion and a rational witness

Every coordinate on $H_t$ and $Q$ has absolute value at most one. By the variance table, losing a relative volume $p_*$ costs at most $45p_*$ in each raw moment ratio to $P$, and losing a relative volume $q_*$ costs at most $36q_*$ in each raw moment ratio to $Q$. Volume decreases can only improve the lower bound in (2). Therefore, when all factors on the right are positive,
$$
 \left(\frac{L_{K_t}L_{K_t^\circ}}{L_{C_8}L_{B_1^8}}\right)^{16}
 \ge \frac{(m_1-A)(m_2-A)^6(m_8-A)(1-B)^8}{v^{10}},
 \quad A=5400t^3,\quad B=151200t^{5/2}.                         \tag{7}
$$
By (5) the right side is $1+(5/5292)t^2+O(t^{5/2})$, proving the theorem for all sufficiently small $t$. For $t=10^{-24}$ exact substitution into (7) gives a lower bound strictly greater than $1+9\cdot10^{-52}$. One may verify the comparison by multiplying positive integers or running the accompanying script. The script checks (3), (4) and the arithmetic of (6)–(7). It is not a formal proof of the geometric inclusions.

## 5. All higher dimensions

The counterexample propagates to each dimension $n\ge8$ by Cartesian product with a cube. To see the normalization explicitly, for centered symmetric $A,B$ of dimensions $a,b$ let $J(A)=\log(L_A L_{A^\circ})$. The expression
$$
 (a+b)J(A\times B)-aJ(A)-bJ(B)
$$
depends only on $a,b$. The primal covariance is block diagonal, the volumes multiply, and the polar is the free sum of $A^\circ,B^\circ$. For a free sum of symmetric bodies the volume factor relative to the product is $a!b!/(a+b)!$ and the covariance blocks are the original ones multiplied by $(a+1)(a+2)/((a+b+1)(a+b+2))$ and its counterpart with $b$. Both follow by integrating in the two gauge radii over their sum at most one. Comparing the formula with the reference pair of cubes proves the assertion. Repeating the eight-dimensional example preserves its strict multiplicative advantage in dimensions divisible by eight.

## 6. A second explicit example with larger separation

The same 22 inequalities give a much larger certified excess with the independent choices $t=10^{-9}$ and $\delta=1/500000$. In this section $\delta$ is no longer $\sqrt t$. Put $\beta=\delta/(1-4\delta)$. The improved estimates are
$$
 p_*\le t^5/(168\beta^4),\qquad q_*\le120t\beta^3.
$$
For the first, the removed length in the absolute first coordinate at a fixed $s$ for a fixed subset $S$ is $(ts-\beta\sum_{i\in S}d_i)_+$. Extend the four deficits to the whole positive orthant when integrating this expression, getting $(ts)^5/(5!\beta^4)$. Each of the remaining two absolute coordinates ranges over $[0,1-s]$. Thus the bound is $8\binom64 t^5\int_0^1 s^5(1-s)^2 ds/(5!\beta^4)$, as stated.

For the polar argument of §3 it suffices to have four of $|u_i|$ at least $\beta|u_1|$. Indeed this already forces $|u_1|\le1-4\delta$, and $\lambda\delta=\beta |u_1|$. In the uniform simplex, the probability of three specified coordinates below $\beta|u_1|$ is at most $6\beta^3$. To see this, integrate first in those three coordinates, bounding their volume by $\beta^3|u_1|^3$. For fixed $r=|u_1|$ the three remaining coordinates have volume at most $(1-r)^3/3!$. Dividing by $1/7!$ gives $\beta^3(7!/3!)\int_0^1 r^3(1-r)^3dr=6\beta^3$. Take the union bound and use the necessary independent condition $|b|>1-t$ as before.

With $A=45 t^5/(168\beta^4)$ and $B=36\cdot120t\beta^3$ in (7), the very same [fraction check](check-counterexample.py) now gives
$$
 \frac{L_{K_t}L_{K_t^\circ}}{L_{C_8}L_{B_1^8}}>1+3\cdot10^{-23}.
$$
This last comparison is for the product itself, after taking the sixteenth root. The check raises the rational right side to the sixteenth power before comparison.

### Checking the larger example by hand

Here is a short check avoiding arithmetic with large numerators. Write $R=L_{K_t}L_{K_t^\circ}/(L_{C_8}L_{B_1^8})$. For $0<t<1/16$, apply $\log(1+z)\ge z-z^2/2$ to the three numerator factors in (4), dropping the positive cubic term of $m_1$, and $\log(1+z)\le z-z^2/2+z^3/3$ to $v$. This yields
$$
 \log(m_1m_2^6 m_8/v^{10})\ge
 \frac5{5292}t^2-
 \left(\frac1{36}+\frac{10}{1029}+\frac{t}{288}\right)t^3
 \ge \frac5{5292}t^2-\frac1{20}t^3.
$$
For the parameters of §6, $\beta=1/499996$ lies between $2\cdot10^{-6}$ and $2.001\cdot10^{-6}$. Hence
$$
 \frac A{t^2}=\frac{45t^3}{168\beta^4}<17\cdot10^{-6},
 \qquad
 \frac B{t^2}=\frac{4320\beta^3}{t}<35\cdot10^{-6}.
$$
Each $m_i\ge1$. Since $\log(1-z)\ge-1.01z$ for $0\le z\le1/1000$, taking logarithms of (7) gives
$$
 \frac{16\log R}{t^2}\ge\frac5{5292}-\frac t{20}
        -8(1.01)(17+35)10^{-6}>\frac1{2000}.
$$
Thus $R-1\ge\log R>10^{-18}/32000>3\cdot10^{-23}$.

