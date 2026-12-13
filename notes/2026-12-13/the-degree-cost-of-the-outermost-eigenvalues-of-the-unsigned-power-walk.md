# The degree cost of the outermost eigenvalues of the unsigned power walk

Let $p$ be prime, $n=\lceil\log_2 p\rceil$, and $x\in\mathbb F_p^\times$ have order greater than $2n^2$. The walk adds one uniform member of $1,x,\ldots,x^{n-1}$. Write
```math
 \Phi_h=n^{-1}\sum_{j=0}^{n-1}\exp(2\pi i h x^j/p).
```
Fix any schedule $g=g(n)\to\infty$ with $g^2=o(n)$. Put $\delta=\exp(-n/g)$ and let $N$ be the fraction of frequencies $h$ with $|\Phi_h|\ge1-\delta$, counting zero. At each eligible prime and multiplier,
```math
 \left|-\ln N-\min\left\{\ln p,\inf_{P(x)=0\bmod p}
       \left(n\ln M(P)+\frac{n\deg P}{2g}\right)\right\}\right|
       \le Cg\ln(2n).                                                 \tag{1}
```
Here $C$ is absolute and the infimum ranges over monic irreducible nontorsion unit polynomials over the integers. A missing candidate gives an infinite infimum. The threshold for sufficiently large $n$ can depend on the schedule. The factor of one half comes from the squared angular deviation in the modulus condition. The logarithmic cost at a fixed mark follows from integer recurrences and a lattice count. Earlier results give the centered-coordinate count at precision $\exp(\sqrt{\ln p})$ and the unsigned-walk count at polynomial precision. [Integer recurrence at square-root precision](../../solved-conjectures/research/lehmer-mahler-measure/recovering-a-common-integer-recurrence-from-one-narrow-orbit.md) · [Unsigned-walk eigenvalues](a-fixed-time-return-for-the-unsigned-walk-on-the-original-powers.md#counting-the-eigenvalues-in-one-shrinking-outer-annulus)

## One nonconstant frequency determines a marked unit

Write $z_j=\exp(2\pi i h x^j/p)$ and $w=n^{-1}\sum_j z_j$. At a counted frequency the variance identity gives $\sum_j|z_j-w|^2=n(1-|w|^2)\le2n\delta$. Thus $\sum_{j<n-1}|z_{j+1}-z_j|^2\le8n\delta$. Let $[a]_p$ be the centered integer representative of $a$. Since $`|\exp(2\pi i y)-1|\ge4\|y\|`$ for distance $`\|y\|`$ to the nearest integer, the length-$`m=n-1`$ segment
```math
 u_j=[h(x-1)x^j]_p,\qquad 0\le j\lt m,
```
has sup norm at most $p\rho$, with $\rho=\sqrt{n\delta}$. Distinct frequencies give distinct first coordinates modulo $p$.

Set $l=\lceil4g\rceil$ and $B=\lfloor1/(2l\rho)\rfloor$. There are more than $p$ words of length $l$ on $0,\ldots,B$, since $l\ln(B+1)\ge(2-o(1))n$ and $\ln p\le n\ln2$. Two evaluations on $1,\ldots,x^{l-1}$ therefore agree. Subtract them, discard any initial zero coefficients and divide by the integer content. This gives a primitive polynomial $D$ with nonzero endpoints, $D(x)=0\bmod p$, degree less than $l$, and coefficient one-norm at most $1/(2\rho)$. The divided content is smaller than $p$ since $g\to\infty$. Every available shift of $D$ applied to the integer segment is a multiple of $p$ of magnitude at most $p/2$, so vanishes. The two nonzero endpoints of $D$ extend the segment to a bilateral rational recurrence.

For a nonzero counted frequency let $R$ be its primitive minimal recurrence with positive leading coefficient and $r=\deg R$. Thus $R$ divides $D$, $1\le r<l$, and $R(x)=0\bmod p$ by the first recurrence equation. For an integer segment of length $m$ and sup norm $S$ reducing to a nonzero geometric progression, the Hankel determinant inequality is
```math
 M(R)^{m-2r+1}\le p\,(2\sqrt r\,S/p)^r.                             \tag{2}
```
The inequality allows any sup norm. It follows from the determinant pencil of the first and last size-$`r`$ Hankel matrices. Its coefficients are divisible by $p^{r-1}$, and its primitive part has Mahler measure $M(R)^{m-2r+1}$. [Proof of the Hankel inequality](../../solved-conjectures/research/lehmer-mahler-measure/recovering-a-common-integer-recurrence-from-one-narrow-orbit.md#one-survivor-supplies-the-polynomial)

With $S/p\le\rho$ we obtain
```math
 (n-2r)\ln M(R)+r\left(\frac{n}{2g}-\tfrac12\ln n-\ln(2\sqrt r)\right)
 \le\ln p .
```
The expression in parentheses exceeds $2\ln2$ for all large $n$, which gives $M(R)<2$. An irreducible factor $P$ marked at $x$ therefore has leading and constant coefficients of magnitude one. Normalize it to be monic. Write $d=\deg P$ and $H=\ln M(P)$. Since $`\|P\|_1\le2^dM(P)`$, $d\le4g+1$ and $g^2=o(n)$, we have $`\rho\|P\|_1<1`$. Every available shift of $P$ annihilates the integer segment of every counted frequency. For each such segment the sequence obtained by applying $P$ still satisfies the recurrence $D$. It vanishes on at least $m-d\ge\deg D$ consecutive indices, so vanishes everywhere. Irreducibility gives $P$ as the minimal recurrence of each nonzero segment. The order excludes cyclotomic $P$, since for a cyclotomic order $q$ divisible by the order of $x$ one has $\varphi(q)\ge\sqrt{q/2}>n>d$. The elementary totient bound follows by multiplying the prime-power factors of $\varphi(q)^2/q$, with only the factor for $2^1$ possibly less than one.

## Upper and lower counts at the same mark

Suppose there is a counted nonzero frequency. Every normalized segment $u/p$ belongs to the same $d$-dimensional real recurrence space. The difference of two distinct segments satisfies $P$ and is nonzero modulo $p$ on its first site. Consequently its bilateral minimal recurrence is $P$ and its normalized sup norm is at least
```math
 s_0=(2\sqrt d)^{-1}\left(M(P)^{m-2d+1}/p\right)^{1/d}
```
by (2). Packing sup-norm balls of radius $s_0/2$ gives $pN\le(1+2\rho/s_0)^d$. Use $(1+a)^d\le2^d\max(1,a^d)$, $H<\ln2$, and $\ln\rho=\tfrac12\ln n-n/(2g)$. This yields
```math
 -\ln N\ge\min\left(\ln p,nH+\frac{nd}{2g}\right)-O(d\ln(2n)).
```
With no counted nonzero frequency $-\ln N=\ln p$. This proves the lower side of (1).

For the other side, take **any** marked unit candidate of cost at most $\ln p$, so $d\le2g\ln2<n$ and $H\le\ln2$. Choose a root $\alpha$. Let $v_j$ be the integral coordinate vector of $\alpha^j$ in the power basis and let $G=\sum_{j<n}v_jv_j^{\mathsf T}$. Its first $d$ columns in the underlying power list are the standard basis and hence $G\succeq I$. If $V$ is the Vandermonde matrix on the conjugates of $\alpha$, the rows of $V[v_0\ \cdots\ v_{n-1}]$ have Euclidean norm at most $\sqrt n\max(1,|\sigma\alpha|^{n-1})$. Since $`|\det V|^2=|\mathop{\mathrm{disc}}P|\ge1`$, the Gram determinant inequality gives
```math
                    \sqrt{\det G}\le n^{d/2}e^{(n-1)H}.
```
Let $a=(1,x,\ldots,x^{d-1})$ in integer representatives. The real lattice $\Lambda=\mathbb Z^d+\mathbb Za/p$ has covolume $1/p$. Each point $y$ in $\Lambda$ with $`\|G^{1/2}y\|_2\le c\sqrt{n\delta}`$ gives a counted frequency. Indeed $v_j^{\mathsf T}y\equiv hx^j/p\bmod1$ and $1-\Re\Phi_h\le 2\pi^2 y^{\mathsf T}Gy/n\le\delta$ when $c$ is small enough. Distinct lattice points in this ellipsoid give distinct frequencies, since its diameter is less than one. Some translate of the half-sized ellipsoid contains at least $p$ times its volume many lattice points, by averaging translates over a fundamental cell. Subtract one of these lattice points to put all differences inside the original ellipsoid. The volume of the Euclidean unit ball is at least $(2/\sqrt d)^d$ by an inscribed cube. We get
```math
 N\ge\max\left(p^{-1},\ e^{-(n-1)H}\delta^{d/2}(c'/\sqrt d)^d\right)
```
with $c'>0$ absolute. Taking all candidates, including the option supplied by the zero frequency, proves (1).

## A single diagonal limit and the iterated-log scales

Put $`H_*=\inf_\alpha\ln M(\alpha)`$ over nontorsion algebraic units. At every schedule above the linear-scale coefficient is precisely
```math
        \liminf_{p\to\infty}\ \min_x\frac{-\ln N}{n}=H_* .           \tag{3}
```
Indeed $`H_*<\ln2`$, for example by the plastic unit. Equation (1) gives the lower inequality. Every fixed unit has arbitrarily large eligible scalar reductions. Its degree term per site tends to zero there, giving the reverse inequality. Accordingly the gap asks whether the value in (3) is positive. [Eligible degree-one reductions](../2026-12-12/the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md#choosing-reductions-at-the-degree-scale)

Define $F(v)=(\ln v/\ln\ln v)^3$ for large $v$, and $\mathcal D=\liminf_{\deg\alpha\to\infty}F(\deg\alpha)\ln M(\alpha)$. For each fixed $0<A<\mathcal D$,
```math
       -\ln N\ \ge\ (A-o(1))\frac{n}{F(g)}
```
uniformly over eligible marks along the schedule. Any relevant candidate has $d\le2g\ln2$ and thus $F(d)\le(1+o(1))F(g)$ at unbounded degrees. Bounded degrees have a positive measure gap by finiteness at bounded degree and bounded measure. The error in (1) is $o(n/F(g))$ since $g^2=o(n)$. Louboutin's estimate gives $\mathcal D\ge9/4$. [Degree-dependent coefficient and lower bound](two-positions-per-block-suffice-for-many-distinct-sums-in-a-prime-cycle.md#passing-the-pairs-through-reduction)

Under the additional conditions that $g$ is eventually nondecreasing and $g(n+1)/g(n)\to1$, the sharper assertion is
```math
           \liminf_{p\to\infty}\ \min_x\frac{F(g(n))}{n}(-\ln N)
                      =\mathcal D .                                    \tag{4}
```
This includes $g(n)=\ln^{(k)}n$ for every fixed positive integer $k$, with $\ln^{(k)}$ denoting the iterated natural logarithm.

It remains to prove the upper inequality when $\mathcal D<\infty$. Take units of degree $d\to\infty$ with $F(d)H\to\mathcal D$. Put $G_d=d(\ln d)^4$ and choose the first sufficiently large integer $n_0$ with $g(n_0)\ge G_d$. The ratio assumption gives $g(n_0)\sim G_d$, while $g^2=o(n)$ gives $n_0/G_d^2\to\infty$. There are eligible reductions with $\ln p=(\ln2)n_0+O(1)$. To apply the degree-one prime estimate, the logarithm of the discriminant and degree factor is $O(d\ln d)$ at $H=o(1)$, hence negligible compared with $n_0$. The number of prime divisors of norms of $\alpha^j-1$ through $j=O(n_0^2)$ is polynomial in $n_0$ and is smaller than the supply of degree-one primes in the fixed-ratio interval. This is the same interval argument as at the degree scale with a larger target logarithm. [Degree-one prime estimate and exclusion of low orders](../2026-12-12/the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md#choosing-reductions-at-the-degree-scale)

At these primes $n=n_0+O(1)$, $g(n)\sim G_d$, and $F(g(n))/F(d)\to1$. The regularization cost $F(g(n))d/g(n)\to0$. The lower count for the chosen candidate now proves (4). In particular at $g(n)=\ln n$ the unconditional exponent is at least $(9/4-o(1))n(\ln\ln\ln n/\ln\ln n)^3$. Repeated logarithms give stronger bounds for correspondingly thinner annuli. Each fixed iterated logarithm still tends to infinity, so these bounds alone leave the uniform positive exponent open.

## Which angles carry the eigenvalues

The centered cap $\Re\Phi_h\ge1-\delta$ satisfies the same variational estimate (1). It is contained in the modulus annulus, and the ellipsoid used for the lower count lies in the cap. The entire annulus has a stronger angular description. Suppose it contains a nonzero frequency, let $P$ be its recovered polynomial, and put $q=|P(1)|$. Then $q\ge1$, since $P$ is nontorsion and irreducible. If $\theta_h=\arg(\Phi_h)/(2\pi)$ is measured in turns,
```math
       \|q\theta_h\|\le C\|P\|_1\sqrt{n\delta}.
```
Indeed lift each $hx^j/p$ to a real number $y_j$ within $C\sqrt{n\delta}$ of $\theta_h$, using the variance identity. The integer $\sum_i P_i y_{j+i}$ is within $`C\|P\|_1\sqrt{n\delta}=o(1)`$ of $P(1)\theta_h$, uniformly in $j$. All these integers thus have the same value $b$. This assigns every mode to a unique one of the $q$ directions $b/P(1)$ modulo one.

There is a relative count of the modes at each of these angles. Take any marked candidate with $d\le 2g\ln2$, $H<\ln2$, and assume the positive difference
```math
       S=\ln p-(n-1)H-nd/(2g)
       \qquad\text{satisfies}\qquad S/(d\ln(2d))\to\infty .
```
In this range the earlier ellipsoid lower bound ensures a nonzero mode. The marked candidate annihilates the narrow differenced segment of each counted mode by $`\rho\|P\|_1=o(1)`$, and so agrees with the recovered polynomial. Put $R_0=\sqrt{n\delta/(2\pi^2)}$, $\bar v=n^{-1}\sum_{j<n}v_j$, and $G_c=\sum_{j<n}(v_j-\bar v)(v_j-\bar v)^{\mathsf T}$. Write $V_d$ for the volume of the Euclidean unit ball. Uniformly in the directions $b/P(1)$, the fraction of all frequencies assigned to any one of them is
```math
                   (1+o(1))\frac{V_d R_0^d}{\sqrt{\det G_c}} .          \tag{5}
```
In particular their total mass is asymptotically distributed equally among the $q$ directions. The condition on $S$ holds whenever $N=\exp(-o(n))$ and $P$ is the recovered polynomial, by its packing bound and $d\ln n=o(n)$.

To establish (5) fix one direction $t=b/P(1)$. Subtract $t$ from the lifted phase coordinates $y_j$ of a mode. The resulting sequence satisfies $P$ exactly because $P(1)t=b$. Consequently its entries equal $s_j=v_j^{\mathsf T}z$ for a point $z$ in $\Lambda-t\mathbf1$, using the first $d$ values as coordinates and choosing lifts of $t$ consistently. Conversely, in these translated coordinates $t+s_j$ gives precisely the phases of the residue indexed by the lattice point. Indeed $P(1)t\in\mathbb Z$ makes evaluation modulo one at the constant phase $t$ compatible with the recurrence $P$.

The centered form $G_c$ is positive definite. A vector in its kernel would generate a constant recurrence sequence, which vanishes by $P(1)\ne0$ and then has zero initial coordinates. Write $\bar s=n^{-1}\sum_js_j$. The squared norm in this form is $\sum_j(s_j-\bar s)^2$. On a ball of radius $2R_0$, all the centered deviations are $O(\sqrt{n\delta})$, and applying $P$ gives $`|\bar s|\le2R_0\|P\|_1/q`$. In particular all the entries are $o(1)$, each point corresponds to a unique frequency within this chart, and its angular direction is $t$ whenever it meets the annulus threshold. For modes already in this direction the variance bound on their original lifts gives the same $O(\sqrt{n\delta})$ bound on the centered deviations. Expanding $1-\cos(2\pi(s_j-s_i))$ in the identity for $1-|\Phi_h|^2$ now gives
```math
       1-|\Phi_h|=\frac{2\pi^2}{n}\sum_j(s_j-\bar s)^2(1+O(n\delta)).
```
Thus the chart is bounded between the translated lattice counts in balls of radii $R_0(1\pm C n\delta)$ in the $G_c$ norm.

For completeness the covering radius for this norm is at most the covering radius in the $G$ norm since $G_c\preceq G$. Take any nonzero $`k\in\Lambda^*`$. It represents a nonzero algebraic integer $\beta$ in the power basis whose norm is divisible by $p$ since $a^{\mathsf T}k\equiv0\bmod p$. The shortest real coefficient solution to $k=\sum_{j<n}c_jv_j$ has Euclidean norm $`\|G^{-1/2}k\|_2`$, by least squares. Applying Cauchy–Schwarz to the evaluated powers at every embedding yields
```math
        p\le |N(\beta)|\le n^{d/2}e^{(n-1)H}\|G^{-1/2}k\|_2^d .
```
Euclidean covering transference for $G^{1/2}\Lambda$ now bounds the covering radius $\mu_c$ in the $G_c$ norm by $`C d\sqrt n\,(e^{(n-1)H}/p)^{1/d}`$. Hence $d\mu_c/R_0\ll d^2e^{-S/d}=o(1)$. Counting the Voronoi cells intersecting a translated ball sandwiches its count times the covolume between the volumes at radii decreased and increased by $\mu_c$. Also $dn\delta=o(1)$, so the two relative volume errors tend to zero uniformly. Dividing the count by $p$ proves (5). [Aggarwal and Stephens-Davidowitz, Euclidean covering transference](https://arxiv.org/abs/1907.09020)

The total count can be written without the angular multiplicity. Define $Q(T)=(T-1)P(T)$ and let $G_Q$ be the power Gram matrix for $1,T,\ldots,T^{n-1}$ in the standard integral basis of $\mathbb Z[T]/Q$. The integral map $f\mapsto(f\bmod P,f(1))$ has determinant of absolute value $q$, by using $1,T,\ldots,T^{d-1},P$ as a basis in its domain. It sends the columns for $Q$ to $(v_j,1)$. Their Gram matrix has determinant $n\det G_c$ by the Schur complement, so $n\det G_c=q^2\det G_Q$. Summing (5) over directions gives
```math
                        N=(1+o(1))\frac{\sqrt n\,V_dR_0^d}{\sqrt{\det G_Q}} .
```
