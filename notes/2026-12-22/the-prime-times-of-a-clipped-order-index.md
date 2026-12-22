# The prime times of a clipped order index

The log index of a power order and the charge for close rotated pairs can be estimated together. Smoothing the conjugates on small circles gives a single probability law on the positive integers. Its divisibility probabilities control losses at every admissible stride of the original minimizing word. At larger strides we obtain an unconditional lower bound on the combined charge for almost every prime in a dyadic interval.

## Prime times

Let $z$ be a nontorsion algebraic unit of degree $d$ and log Mahler measure $0\lt H\le\ln 2$, with conjugates $`z_i`$ and minimal polynomial $P$. Put

~~~math
 u_i=\ln|z_i|,\qquad
 \Gamma=\sum_{i\lt j}|u_i-u_j|,\qquad dH\le\Gamma\le2(d-1)H .
~~~

Indeed $`\sum u_i=0`$ and $`\sum |u_i|=2H`$, so the bounds follow from Jensen and the triangle inequality. For every integer $q\ge2$ preserving the degree use the [order index and rotated pairs](a-lower-bound-from-the-even-position-subgroup.md#the-two-terms), with constant radius $r$,

~~~math
 I_q=\ln[\mathbb Z[z]:\mathbb Z[z^q]],\qquad
 B_q(r)=\sum_{i\lt j}\ \sum_{\substack{\zeta^q=1\\\zeta\ne1}}
               \ln^+\frac{r}{|z_i-\zeta z_j|}.
~~~

Here $\ln^+ v=\max(0,\ln v)$. In $`I_q+B_q(r)`$ each log distance is clipped from below at $\ln r$.

**Theorem.** Take $n\ge\max(d,12)$ and $3\le Q\le n/2$. In $[Q,2Q]$ at most $`\log_2 d`$ primes lose degree. For the remaining primes $q$ put $`A_q=2I_q+2B_q(1/n)`$. With absolute constants,

~~~math
 \begin{aligned}
 \sum_q\left(\Gamma-\frac{A_q}{q}\right)_+
       &\ll\frac{d\ln^2 n}{\ln Q},
 \\ \frac{A_q}{q}&\le\Gamma+O\left(\frac{d^2}{n}
                                         +\frac{d\ln n}{Q}\right).
 \end{aligned}                                                        \tag{1}
~~~

Hence if $QH/\ln^2 n\to\infty$, a fraction $1-o(1)$ of **all** primes in this interval preserve degree and satisfy

~~~math
       I_q+B_q(1/n)\ge (1-o(1))q\Gamma/2.                              \tag{2}
~~~

If also $d=o(nH)$, the left side is $(1+o(1))q\Gamma/2$ on this same fraction. All parameters can vary. No assumption on torsion quotients of distinct conjugates is needed. Indeed, if distinct primes each lose degree, raising successively to their powers gives a strictly descending tower of fields. For each new prime two conjugates differing by a primitive root of that order still differ after raising to the product of the preceding primes. Their images coincide at the new step. This proves the count of losing primes. The asymptotics follow from (1), $\Gamma\ge dH$ and the prime number theorem.

For example with $n=d^3$, the clipped result needs only $QH/\ln^2 d\to\infty$ and $Q\le d^3/2$. The [earlier estimate for the index alone](../../research/lehmer-mahler-measure/near-linear-prime-times-detect-the-growth-of-power-order-indices.md) controls the cost of extremely close pairs separately and gets a positive proportion on the scale $d\ln d+d/H$. Here the close pairs contribute directly to the [finite volume inequality (1a)](a-lower-bound-from-the-even-position-subgroup.md#the-two-terms). For instance if $n/(2Q)\ge d$, (2) gives

~~~math
 \ln Z_P(n)-\ln Z_{P_q}(\lfloor n/q\rfloor)
           \ge d\ln q+(1-o(1))q\Gamma/2
~~~

on the same fraction, since taking the constant radius $1/n$ costs $O(d)=o(q\Gamma)$. The volumes use the respective power bases.

## One divisibility law

Fix $r=1/n$ or $1/(3n)$. Let $\nu$ have total mass $d$, giving uniform mass one to each circle of radius $r$ centered at $`z_i`$, with multiplicities. For complex $v$ in its support put $`u(v)=\ln|v|`$. Define

~~~math
 \begin{aligned}
 M_r &=\iint\max(u(v),u(w))\,d\nu(v)d\nu(w),
 \\ a_l(r)&=\frac1l\iint e^{-l|u(v)-u(w)|}
              \cos(l(\arg v-\arg w))\,d\nu(v)d\nu(w),\qquad l\ge1,
 \\ E_r&=\sum_{l\ge1}a_l(r),\qquad E_{r,q}=\sum_{q\mid l}a_l(r).
 \end{aligned}
~~~

The angular kernel used in the earlier index estimate gives $`a_l(r)\ge0`$. Indeed $`e^{-l|x|}`$ is the Fourier transform of $l/(\pi(l^2+t^2))$ with exponential $e^{itx}$, and integration gives the average of a squared absolute value divided by $l$. Each $u(v)$ has circle mean $`u_i`$ and differs from it by $O(r)$ since $`|z_i|\ge1/2`$. Convexity and $`\sum_{i,j}\max(u_i,u_j)=\Gamma`$ give

~~~math
                 \Gamma\le M_r\le\Gamma+O(d^2r).
~~~

Write $`\mathcal L(\zeta)=\iint\ln|v-\zeta w|\,d\nu(v)d\nu(w)`$ for $`|\zeta|=1`$. Then

~~~math
 \mathcal L(\zeta)=M_r-\sum_{l\ge1}a_l(r)\mathop{\mathrm{Re}}(\zeta^l),
 \qquad 0\lt E_r=M_r-\mathcal L(1)\ll d\ln n.                           \tag{3}
~~~

To see the identity, factor out the larger modulus in each pair, expand the logarithm with an Abel factor $\rho^l$, and let $\rho\uparrow1$. Interchanging the two variables cancels the sine terms. The singularity is integrable by averaging first over a single circle, which replaces $`\ln|v-\zeta w|`$ by $`\ln\max(r,|z_i-\zeta w|)`$. For $`|b|\le1`$ one has $`|1-\rho b|\ge\sqrt{\rho}|1-b|`$, so dominated convergence applies. At $\zeta=1$ the series converges by monotonicity, giving absolute convergence for every $\zeta$. For the upper bound, averaging the off-diagonal terms twice gives at least $`\ln|\mathop{\mathrm{disc}}P|\ge0`$ in total, and the diagonal terms give exactly $d\ln r$. Positivity is strict. If every $`a_l(r)`$ vanished, the Fourier representation and continuity at $t=0$ would give $\int e^{il\arg v}d\nu(v)=0$ for every $l\ge1$. This would make the angular projection of $\nu$ uniform. Its support is covered by $d$ arcs of total length at most $`2d\arcsin(2r)<2\pi`$, a contradiction.

For $2\le q\le n$ preserving degree the following identity and bounds hold simultaneously,

~~~math
 \begin{aligned}
   E_r-q E_{r,q}+(q-1)M_r
       &= 2I_q+d\ln q+C_q(r),
          \\ 2B_q(r)&\le C_q(r)\le 2B_q(3r).
 \end{aligned}                                                        \tag{4}
~~~

Indeed the left side is $`\sum_{\zeta^q=1,\ \zeta\ne1}\mathcal L(\zeta)`$ by (3). Before smoothing, its off-diagonal terms give $`2I_q`$ by the Vandermonde formula

~~~math
  e^{I_q}=\prod_{i\lt j}\left|\frac{z_i^q-z_j^q}{z_i-z_j}\right|.
~~~

The diagonal terms give $d\ln q$ by the unit norm and $`\prod_{\zeta\ne1,\ \zeta^q=1}|1-\zeta|=q`$. They do not change under smoothing, since $`|z_i-\zeta z_i|\ge2/q\ge2r`$. Generally a pair at distance $b$ has mean log distance at least $\ln\max(r,b)$, by averaging twice. For $b\ge2r$ it has mean exactly $\ln b$ by the circle formula. For $`b<2r`$ the first circle average gives $`\ln\max(r,|z_i-\zeta w|)\le\ln\max(r,b+r)\le\ln(3r)`$, so the second average also satisfies that bound. Summing proves (4).

## Counting prime divisors

We have uniformly for both radii

~~~math
              \sum_{l\ge1} a_l(r)\ln(2l)\ll d\ln^2 n.                \tag{5}
~~~

Up to $n^{10}$ this follows from (3). For a point $v$ uniform on one circle and any fixed $w$ in the support, the probability that $`|u(v)-u(w)|\le t`$ is $O(\sqrt{t/r})$. Indeed for $`0<t\le1`$ the squared modulus must lie in an interval of length $O(t)$ and it is a constant plus $`2r|z_i|`$ times the cosine of a uniform angle. The cosine has mass $O(\sqrt b)$ in any interval of length $b$. For $t>1$ the bound is immediate. Integration against $`l e^{-lt}\,dt`$ gives $`a_l(r)\ll d^2\sqrt n\,l^{-3/2}`$, which suffices for the tail.

Each $l$ has at most $\ln l/\ln Q$ distinct prime factors in the interval. Thus $`\sum_q E_{r,q}\ll d\ln^2 n/\ln Q`$ even including the losing primes. Taking $r=1/(3n)$ in (4) gives

~~~math
       \Gamma-A_q/q\le E_{r,q}+(\Gamma+d\ln q)/q
~~~

at each preserving prime. Summing proves the first part of (1). Taking $r=1/n$ gives $`A_q/q\le M_r+E_r/q`$, proving the second.

## At the original minimizing word

Use the [same minimizing pairs and condition (4)](a-lower-bound-from-the-even-position-subgroup.md#at-the-original-minimizing-multipliers) under failure of uniform exponential growth. In that notation $n=2^j$, $`S_j=ns_j`$, and $`X=S_j-nH`$ for the full-width lift $z$. Set $r=1/(3n)$ and let $`\mu(l)=a_l(r)/E_r`$. For every stride admitted in (5) there we have

~~~math
 \begin{aligned}
 E_r&\ge X-O\left(Xs_j^{1/3}/\ln(1/s_j)\right),
 \\ 2S_jL_j(q)&\ge E_r(1-q\mu(q\mid l))+(q-1)M_r+d\ln q
                    -O\left(Xs_j^{1/3}/\ln(1/s_j)\right).
 \end{aligned}                                                        \tag{6}
~~~

Here $\mu(q\mid l)$ denotes the probability that a random $l$ is divisible by $q$. The second line follows immediately from (4) and the subgroup estimate at radius $1/n$, whose $O(d)$ perturbation cost is absorbed in the stated error.

For the first line, draw independent $`w_i`$ on the circles and write $`\Delta(w)=\prod_{i\lt j}(w_i-w_j)^2`$. Then $`\mathbb E\ln|\Delta(w)|=\mathcal L(1)-d\ln r`$. Hadamard on the first $d$ power columns and $`\mathbb E\sum_i\ln^+|w_i|\le H+O(dr)`$ give

~~~math
    \mathbb E\ln|\Delta(w)|\le d\ln d+O(d),\qquad
                 E_r\ge d\ln(n/d)-O(d).
~~~

Use the [sum of absolute minors](a-lower-bound-from-the-even-position-subgroup.md#perturbing-the-full-word) $Z(w)$ for the first $n$ powers in the remainder basis. Its logarithm satisfies the circle submean inequality in each variable, since the minors are polynomials and one may freeze phases giving equality in the triangle inequality at the center. Thus $`\ln Z_P(n)\le\mathbb E\ln Z(w)`$. The evaluation matrix has rows of Euclidean norm at most $`\sqrt n\max(1,|w_i|^{n-1})`$. Passing from the sum of absolute minors to the sum of their squares, then using Cauchy–Binet and Hadamard, gives

~~~math
 \begin{aligned}
 \ln Z_P(n)&\le nH+\tfrac12\ln\binom nd
          +\tfrac12 d\ln n-\tfrac12\mathbb E\ln|\Delta(w)|+O(d)
   \\ &\le nH+\tfrac12 E_r+\tfrac12 d\ln(n/d)+O(d)
    \le nH+E_r+O(d).
 \end{aligned}
~~~

The native binary set is contained in the zonotope. Adding the half-open fundamental cube on the first $d$ powers gives a disjoint union of cells in the doubled zonotope, one cell of unit volume for each distinct sum. Thus its log count is at most $`\ln Z_P(n)+d\ln2`$. The [full-width transfer in the proof of (5)](a-lower-bound-from-the-even-position-subgroup.md#at-the-original-minimizing-multipliers) gives the native log count $`S_j+o(Xs_j)`$ and $`d\ll Xs_j^{1/3}/\ln(1/s_j)`$. This proves (6).

In particular any fixed positive deficit of the divisibility probability relative to $1/q$ forces loss $`\gg X/S_j`$ at that stride. The prime range in (2) still lies beyond the range $`q\le c/s_j`$ used in the [capped loss estimate](a-logarithmic-bound-for-capped-losses-at-odd-prime-strides.md). Neither (2) nor (6) gives the required lower bound on $`jL_j(q)`$ there.
