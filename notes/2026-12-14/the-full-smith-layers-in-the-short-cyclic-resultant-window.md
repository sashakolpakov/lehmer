# The full Smith layers in the short cyclic-resultant window

Let $P$ be the monic irreducible polynomial of a nontorsion algebraic unit, of degree $d$. Write $H=\ln M(P)$ and assume $H\le B$ for a fixed $B$. For an integer $s\ge1$ form the finite abelian group and two positive integers
```math
 C_s=\mathbb Z[T]/(P,T^s-1),\qquad R_s=|C_s|=|\mathop{\mathrm{Res}}(P,T^s-1)|,
 \qquad U_q=|\mathop{\mathrm{Res}}(P,\Phi_q)|.
```
Here $\Phi_q$ is the cyclotomic polynomial of order $q$. Uniformly as $d\to\infty$, the median over the $d$ consecutive periods $d\le s<2d$ satisfies
```math
    H/8\ \le\ \mathop{\mathrm{median}}_{d\le s<2d}\frac{\ln R_s}{s}
       \ \le\ (1+o(1))H .                                             \tag{1}
```
The lower inequality holds in every sufficiently large degree. Either middle order statistic may be used for even $d$. This fixes the period window independently of the unknown measure gap. A positive lower bound for this median in every sufficiently large degree with $M(P)\le2$ is equivalent to a fixed positive fraction of original power positions with distinct subset sums. A lower bound $H\ge h>0$ gives the fraction $0.67/\lceil\ln23/(2h)\rceil$. Finite smaller degrees have a positive minimum logarithmic measure in this bounded range. The lower bound on the median independent of $H$ and $d$ remains open. [Prime-field equivalence](../2026-12-13/a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md) · [Selection bound](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md)

A second result gives a positive fraction if a single Smith invariant at any period $s\le2d$ has a prime-power divisor $\ell^k$ with $k\ge\eta d/\ln d$ for fixed $\eta>0$. This uses the exponent $k$ itself, even for small $\ell$ and small nullity at the first layer. In fact all Smith exponents at every such period are $O_B(d/\ln d)$.

## Divisor counts transfer the primitive estimates to the full groups

Write $a_q=\ln U_q-\varphi(q)H$, so that $\ln R_s-sH=\sum_{q\mid s}a_q$. We use the following squarefree cyclotomic product estimate. There is a set $J$ of at most $d/2+2$ orders such that for every $`S\subseteq\{1,\ldots,2d\}`$, with $N=\sum_{q\in S}\varphi(q)$, one has
```math
        \sum_{q\in S}a_q\ll_B\sqrt{dN}\ln(3d).
```
The same bound holds with absolute values around the sum if $S\cap J$ is empty. This follows from the reflected-discriminant estimate for the smoothed logarithmic kernel against the distinct primitive roots in $S$. At most one root of unity among the sampled orders can approach each conjugate at the smoothing scale, and each complex conjugate pair marks at most one order. [Squarefree product estimate, equation (4)](../../research/lehmer-mahler-measure/the-median-cyclotomic-resultant-at-the-degree-of-the-input.md#a-bound-uniform-over-subsets-of-orders)

Group the orders into dyadic blocks $Q\le q<2Q$. The total $N$ on each is at most $2Q^2$. Taking $S$ first to be all positive errors there, then all negative errors outside $J$, gives
```math
 \sum_{q\le2d}\frac{(a_q)_++\mathbf1_{q\notin J}(-a_q)_+}{q}
                   \ll_B\sqrt d\,\ln^2(3d).
```
For $q\in J$, the remaining deficit $(-a_q)_+$ is at most $\varphi(q)H$ since $U_q$ is a positive integer. The right hand side divided by $d$ is $o(H)$ uniformly by the degree lower bound $H\gg(\ln\ln d/\ln d)^3$. [Voutier's bound](https://doi.org/10.4064/aa-74-1-81-95)

Put $z_s=(\ln R_s)/s$ and $h_d(q)=\sum_{d\le qm<2d}1/m$, summing over positive integers. The divisor $q$ has weight $h_d(q)/(dq)$ in the mean of $z_s$. For $t=\lceil d/q\rceil$ the possible $m$ run from $t$ to at most $2t-1$. Therefore $h_d(q)\le1$ and $h_d(q)\le5/6$ if $q<d$. Indeed $\sum_{m=t}^{2t-1}1/m$ decreases with $t$ and its value at two is $5/6$. The preceding dyadic estimate shows
```math
  \frac1d\sum_s(z_s-H)_+=o(H),\qquad
  \frac1d\sum_s(H-z_s)_+\le
       \frac H d\sum_{q\in J,\ q<2d}\frac{\varphi(q)}q h_d(q)+o(H).
```
For $d\le q<2d$ the summand is $\varphi(q)/q$ and is at most $5/6$ when $q$ is divisible by $2,3$ or $5$. At most $4d/15+O(1)$ orders in that interval are coprime to thirty. Using $|J|\le d/2+2$ bounds the sum by $(5/12+2/45)d+O(1)=83d/180+O(1)$. Thus the normalized mean excess is $o(H)$ and the mean deficit is at most $(83/180+o(1))H$. Markov's inequality on each side already gives a median between $(7/90-o(1))H$ and $(1+o(1))H$. The short rational calculation below improves the lower bound in (1) to $H/8$.

For the unnormalized counts, the number $n_d(q)$ of multiples of $q$ in the window satisfies $q n_d(q)<2d$. Applying the dyadic bound and summing at most $2H$ per marked order gives
```math
 (1/2-o(1))dH\ \le\ \frac1d\sum_{s=d}^{2d-1}\ln R_s
                         \ \le\ (3/2+o(1))dH.
```
Thus by period $2d-1$ the full determinant reaches at least $\exp((1/2-o(1))dH)$ on every input. The mean estimate over a longer window previously gave $\exp(\beta d)$ by a period of order $d/H$ for fixed $\beta$. [Earlier cyclic estimate, equations (DA1) and (DA7)](../../research/lehmer-mahler-measure/degree-uniform-average-of-cyclic-resultants.md)

## A rational bound for the loss at the median

Let $x=q/d$ and $h(x)=\sum_{1\le mx<2}1/m$. For $x<1/6$ use the upper bound $h_0=\sum_{m=6}^{11}1/m$ by monotonicity of the harmonic block. On $[1/6,2)$ the function is constant between its breakpoints $1/j$ and $2/j$. Let $g(r)=\prod_{p\mid\gcd(r,210)}(1-1/p)$ and take $\lambda=2/3$. For any set of at most $d/2+2$ orders, its total normalized loss weight is at most
```math
 \lambda(1/2+2/d)+\frac1d\sum_{q<2d}(g(q)h(q/d)-\lambda)_+ .
```
On each interval between the finitely many breakpoints, each residue class modulo 210 has its interval length times $d/210$ members, with bounded rounding error. Using $h_0$ on the initial interval gives the following upper limit for the last display:
```math
 D_0=\frac{367341893}{840435750},\qquad 1-2D_0>1/8.
```
Here is the exact rational sum. The outer $1/3$ is $\lambda/2$. The finite set of interval endpoints includes zero and two.

~~~gp
v=vecsort(Set(concat([0],concat(vector(6,j,1/j),vector(12,j,2/j)))),(a,b)->sign(a-b)); D0=1/3;
for(i=1,#v-1,my(a=v[i],b=v[i+1],t=(a+b)/2,h=if(a==0,sum(j=6,11,1/j),sum(j=1,12,if(1<=j*t && j*t<2,1/j,0))));D0+=(b-a)/210*sum(r=1,210,max(0,h*eulerphi(gcd(r,210))/gcd(r,210)-2/3)));
if(D0!=367341893/840435750 || 1-2*D0<=1/8,error("median weights"));
~~~

The previous mean-deficit bound therefore improves to $(D_0+o(1))H$. Each period with $z_s\le H/8$ spends at least $7H/8$ of deficit, so strictly fewer than half the periods can have this rate in sufficiently large degree. This proves (1).

## How deep can one prime-power divisor of a Smith invariant be?

Let $k_s=\max_\ell v_\ell(\exp C_s)$, taking zero for the trivial group. For every $s\le2d$ one has the uniform bound
```math
 k_s\le(1+o(1))\frac{\ln R_s}{\ln d}
                         +o\left(\frac{dH}{\ln d}\right).              \tag{2}
```
Set $A=\mathbb Z[T]/(T^s-1)$ and $D=\bigoplus_{q\mid s}\mathbb Z[\zeta_q]$, using evaluation at one primitive root of each order. Then $sD\subseteq A\subseteq D$. Indeed the inverse discrete Fourier formula for an integral tuple of conjugate values has its $`j`$th coefficient equal to $`s^{-1}\sum_{q\mid s}\mathop{\mathrm{Tr}}(y_q\zeta_q^{-j})`$, with integral numerator. Consequently the largest $\ell$-primary Smith exponent in $A/PA$ is at most $v_\ell(s)$ plus the largest such exponent in $D/PD$. To see this, localize at $\ell$. If $\ell^u D\subseteq PD$, multiply the inclusion $\ell^u A\subseteq PD$ by $\ell^{v_\ell(s)}$ to put its right hand side in $PA$.

In the order-$`q`$ summand write $q=\ell^b m$ with $(m,\ell)=1$. At a prime above $\ell$ the cyclotomic ramification and residue degrees are $e=\varphi(\ell^b)$ and $`f=\mathop{\mathrm{ord}}_m(\ell)`$, with $f=1$ for $m=1$. If $P(\zeta_q)$ has valuation $t$ in local uniformizer units, the additive quotient of this local ring has $\ell$-primary exponent $\ell^{\lceil t/e\rceil}$ and contributes $tf\ln\ell$ to $\ln U_q$. In particular $\lceil t/e\rceil\le1+\ln U_q/(ef\ln\ell)$. [Cyclotomic local decomposition](https://encyclopediaofmath.org/wiki/Cyclotomic_field)

Always $ef\ln\ell\ge\ln(q/2)$ and $ef\ln\ell\ge\ln2$. For $b=0$ the first bound follows from $m\mid\ell^f-1$ when $m>1$. For $b>0$ and $e-1\ge b$, use $f\ln\ell\ge\ln m$ and $(e-1)f\ln\ell\ge b\ln\ell$. The remaining pairs $(\ell,b)$ are $(2,1)$ and $(2,2)$. In the first case $f\ln2\ge\ln m=\ln(q/2)$. In the second, $2f\ln2\ge\ln(2m)$ since $2^f\ge2$ and $2^f>m$.

If $q\le d/\ln^{14}(3d)$, the single-order upper estimate gives $\ln U_q\ll_B q+\sqrt{dq}\ln(3d)=o(dH/\ln d)$ uniformly. Larger $q\le2d$ have $\ln(q/2)=(1+o(1))\ln d$ and $\ln U_q\le\ln R_s$ whenever $q\mid s$. Now $v_\ell(s)\le\log_2(2d)=o(dH/\ln d)$. Taking the maximum over all local components proves (2). In particular $\ln R_s\le d\ln2+sH$ gives the asserted depth bound, reducing exact determinant recovery to $O_B(d/\ln d)$ Smith layers per prime.

If $k_s\ge\eta d/\ln d$, (2) gives $\ln R_s\ge(\eta-o(1))d$. The finite integer Vandermonde bound
```math
       \frac{\ln R_s}d\le\frac{\ln v}{v-1}+\frac{(v+1)sH}{3d}
                 \qquad(v\ge2)
```
then gives a positive lower bound for $H$ by fixing $v$ with $\ln v/(v-1)<\eta/4$. For large $d$ one can take $H\ge3\eta/(4(v+1))$. Finitely many smaller degrees are handled by coefficient finiteness. Conversely a sequence with $H\to0$ has $\max_{s\le2d}\ln R_s/d\to0$ by the same inequality, sending $v\to\infty$ after taking the upper limit. Thus every prime at every period through $2d$ must have Smith depth $o(d/\ln d)$ along such a sequence. For a concrete percentage, if $k_s\ge d/\ln d$ and $d$ is sufficiently large, use $v=3$. This gives $H\ge(3/8)(1-\ln(3)/2)-o(1)>\ln(23)/20$, so at least **6.7 percent** of the original positions have distinct subset sums. [Finite Vandermonde inequality](../../research/lehmer-mahler-measure/degree-uniform-average-of-cyclic-resultants.md#the-period-of-the-first-exponential-count)

## Separating the first layer at each primitive order

For $r_{\ell,s}=\deg\gcd(P\bmod\ell,T^s-1)$ let $S_P(s)=\sum_\ell r_{\ell,s}\ln\ell$. The difference $\ln R_s-S_P(s)$ counts all higher Smith layers with their logarithmic weights. Both parts are nonnegative. The first part itself is a divisor sum $S_P(s)=\sum_{q\mid s}w_q$, with $0\le w_q\le\ln U_q$ at every primitive order.

Indeed, fix $\ell$ and write $q=u\ell^v$ with $u$ prime to $\ell$. For each residue root of $P$ of exact order $u$ and multiplicity $m$, assign the weight
```math
   \bigl(\min(m,\ell^v)-\mathbf1_{v\ge1}\min(m,\ell^{v-1})\bigr)\ln\ell.
```
For $v=0$ interpret the second term as zero. Sum over these roots and all primes to get $w_q$. Telescoping at each order $u\mid s$ gives $S_P(s)$. Modulo $\ell$ each primitive $`u`$th root occurs in $\Phi_q$ with multiplicity $\varphi(\ell^v)$. The increment in parentheses is at most $\min(m,\varphi(\ell^v))$. Smith divisibility for multiplication by $\Phi_q$ on $\mathbb Z[T]/P$ then gives $w_q\le\ln U_q$. In particular the weights and their complements $\ln U_q-w_q$ are finite and computable independently by integer resultants and polynomial gcds.

At $P=T^8+T^5-T^4+T^3+1$, $s=9$, the two nontrivial Smith invariants are $9$ and $27$. Thus $\exp S_P(9)=9<2^{d/2}$ whereas $R_9=243>2^{d/2}$. The primitive norms at orders $1,3,9$ are respectively $3,9,9$. This illustrates the discrepancy at this period. The polynomial is irreducible and signed. Any proper signed subword retaining its signs cannot vanish at the same root, by the degree and the monic leading term. Its support contains neighboring sites, so it gives a gcd-one input on every native interval containing it. It is the degree-eight polynomial in Mossinghoff's table of measures, and replacing $T$ by $-T$ gives the minimal polynomial of the corresponding positive Salem number. [Small-measure polynomials by degree](https://github.com/mossinghoff/Mahler-Measure-Database/blob/main/BestByDegree_200.txt)

~~~gp
P=x^8+x^5-x^4+x^3+1; s=9; d=poldegree(P); A=matcompanion(P)^s-matid(d);
if(!polisirreducible(P)||matsnf(A)!=[27,9,1,1,1,1,1,1]||abs(matdet(A))!=243,error("cyclic Smith group"));
if(vector(3,i,abs(polresultant(P,polcyclo(3^(i-1)))))!=[3,9,9],error("primitive norms"));
if(poldegree(gcd(Mod(1,3)*P,Mod(1,3)*(x^9-1)))!=2,error("first layer"));
~~~
