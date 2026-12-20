# A harmonic sum over multipliers in one rate interval

For an odd $n$-bit prime $p$ and $y\in\mathbb F_p^\times$ write

~~~math
 s_n(y)=\#\left\{\sum_{i=0}^{n-1}e_i y^i:e_i\in\{0,1\}\right\},
                 \qquad L_n(y)=\frac{\ln s_n(y)}n .
~~~

Fix $0<a<b\le\ln2$ and any real function $1\le g(n)\le n$ tending to infinity, however slowly. For each $y$ let $Q(y)$ be the **least odd prime** $q$ satisfying

~~~math
          n/g(n)\le q\le n,\qquad
          \mathop{\rm ord}_p(y^q)>p^{1/3},\qquad L_n(y^q)\lt a.
~~~

Use weight zero when there is no such prime. Define

~~~math
       W_p(a,b;g)=
          \sum_{\substack{y\in\mathbb F_p^\times\\ a\lt L_n(y)\lt b}}
                          \frac{\ln Q(y)}{Q(y)} .
~~~

Each multiplier is counted once, even if many powers work. No polynomial or field degree enters the test. Write $\mathbb E_n$ for the uniform average over the $n$-bit primes and $h$ for the infimum of positive log Mahler measures of algebraic units.

## Two lower bounds

For any finite list of $R$ distinct monic irreducible minimal polynomials of nontorsion units with log measure below $a$,

~~~math
             \boxed{\displaystyle
                    \liminf_{n\to\infty}\mathbb E_n W_p(a,b;g)
                               \ge R\ln(b/a).}                        \tag{1}
~~~

The bound is independent of the degrees. The same proof gives $R\ln(v/u)$ for the part with $u<L_n(y)<v$ for every $a\le u<v\le b$. Even one unit below $a$ gives lists of unbounded length by taking radicals. Thus **a finite lower limit forces $h\ge a$**.

There is also a bound at the scale of the allowed powers. If $h<a$, then for every fixed $C>0$ there is a $\delta>0$ such that at every sufficiently large bit length,

~~~math
                  \boxed{\displaystyle
                    \Pr_n\{W_p(a,b;g)\ge C g(n)\}\ge\delta .}          \tag{2}
~~~

When $g(n)=o(n)$ this holds even if the definition of $Q$ is restricted to $n/g(n)\le q\le 2n/g(n)$. The proportion $\delta$ may decrease with $C$. Equation (2) does not assert divergence of $\mathbb E_n W_p/g(n)$.

**A single prescribed power also suffices.** For any sequence of primes $q_n\to\infty$ with $q_n=o(n)$, the hypothesis $h<a$ implies that for every $C>0$, at a positive proportion of primes at every sufficiently large bit length,

~~~math
  \#\{y:a\lt L_n(y)\lt b,\quad L_n(y^{q_n})\lt a,\quad
                 \mathop{\rm ord}_p(y^{q_n})>p^{1/3}\}
                         \ge C n/q_n .                                \tag{3}
~~~

For example one can take the first prime at least $\sqrt n$. Thus it also suffices to prove an $O(\sqrt n)$ upper bound for this one count on a proportion tending to one of the primes along some unbounded sequence of bit lengths.

For $a\le(\ln2)/68$, if $h\ge a$ then $W_p=0$ for all sufficiently large $p$ by [the all-prime bound (1)](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime), since $p^{1/3}>n$ eventually. In this range it therefore suffices to bound $W_p$ by **any fixed multiple of $g(n)$** on a proportion tending to one of the primes along some unbounded sequence of lengths. The upper bound for any such $a$ remains open.

## Radical degrees

Fix one polynomial $P$ with root $\beta$, degree $d$, field $K=\mathbb Q(\beta)$ and $H=\ln M(\beta)<a$. For each sufficiently large prime $q$, $P(X^q)$ is irreducible. Indeed if $X^q-\beta$ over $K$ has a factor of degree $0<f<q$, the product $z$ of those roots lies in $K$ with $z^q=\beta^f$. As $(f,q)=1$, Bézout gives $w\in K$ with $w^q=\beta$. It is a nontorsion unit of degree at most $d$ with positive log measure at most $H/q$, by summing the positive log moduli over all embeddings of $K$. This is impossible for large $q$. At bounded degree and measure the list of possible minimal polynomials is finite by the coefficient bounds from the elementary symmetric functions. Irreducibility over $K$ gives degree $dq$ over $\mathbb Q$ since a root generates a field containing $\beta$.

For a unit below $a$ we can also arrange irreducibility at **all** positive integers $r$. Choose $\beta$ minimizing positive log measure up to the degree of the given unit, by the same finiteness. A proper factor of $X^r-\beta$ of degree $f$ gives a unit $z\in K$ with $z^r=\beta^f$ and positive log measure at most $fH/r<H$, a contradiction. This is the [primitive descent](many-multipliers-attaining-the-doubling-bound.md#a-unit-with-all-radical-degrees). Every irreducible $P(X^r)$ has the same log measure $H$ by taking the $r$ roots over each conjugate. In particular all the polynomials $P(X^j)$ for $1\le j\le R$ can be used in (1). Here $R$ is fixed before taking the limit in $n$.

## The interval traversed by one polynomial

Let $U_k$ count distinct binary sums of width $k$ at $\beta$ in $K$, and put $A_k=\ln U_k$. We have

~~~math
                     A_k\le kH+O_\beta(\ln(2k)).
~~~

Indeed at each embedding $\sigma$ the sums have modulus at most $k\max(1,|\sigma\beta|)^k$. After division by these radii, distinct sums have distance in the maximum norm at least $(k^d e^{kH})^{-1/d}$ by the nonzero integral norm of their difference. Packing in $d$ real dimensions gives the bound.

For $0<t\le1$ put $k=\lfloor1/t\rfloor$ and define

~~~math
       F(t)=((k+1)t-1)A_k+(1-kt)A_{k+1}.                              \tag{4}
~~~

Whenever $1\le r\le n$ and $P(X^r)$ is irreducible, the native binary support at $\gamma^r=\beta$ has size exactly $\exp(n F(r/n))$. Group the sites by their residues modulo $r$. There are $n-kr$ groups of size $k+1$ and the others have size $k$. The first $r$ powers of $\gamma$ are independent over $K$, so these sizes contribute independent factors to the count.

The function $F$ is continuous, $F(1)=\ln2$ and $\limsup_{t\downarrow0}F(t)\le H$. Also $F(t)/t$ is nonincreasing in $t$, since it interpolates the nondecreasing sequence $A_k$ linearly in $1/t$. Let $t_2$ be the first point with $F(t_2)=b$, and $t_1$ the last point before it with $F(t_1)=a$. Then

~~~math
         a\lt F(t)\lt b\quad(t_1\lt t\lt t_2),\qquad
                      \ln(t_2/t_1)\ge\ln(b/a).                        \tag{5}
~~~

The same argument works for any subinterval as in (1). This is why the measure $dt/t$ gives a lower bound independent of the polynomial.

## Transferring the interval to a prime

Fix a closed subinterval $I$ of positive length inside $(t_1,t_2)$. For all but a proportion tending to zero of the $n$-bit primes the following holds simultaneously for every $1\le r\le n$ with $r/n\in I$ and $P(X^r)$ irreducible. At every root $y$ of $P(X^r)$ modulo $p$,

~~~math
               F(r/n)-\frac{\ln2}{n}\le L_n(y)\le F(r/n).             \tag{6}
~~~

Indeed put $s=\exp(n F(r/n))$ and take one word representing each of the $s$ native values. Reduction to $y$ is defined on the power order by irreducibility and monicity. The upper bound follows. Each difference of distinct representatives has nonzero integral norm of log absolute value at most $dr\ln n+nH$ by the embedding bounds. If the representatives coincide at **any** such root, $p$ divides this norm, by the determinant of multiplication in the power order. Thus a pair costs $O_P(\ln(2n))$ primes of this bit length. A prime at which any root has fewer than $s/2$ values costs at least $s/2$ colliding pairs, by summing the fiber sizes minus one. So the number of bad primes is $O_P(s\ln(2n))$ for this $r$. Since $\max_I F<\ln2$, summing over $r$ costs $o(2^n/n)$. In particular all these $y$ have rates strictly between $a$ and $b$ eventually.

We can also ensure every reduction $x$ of $\beta$ has order above $p^{1/3}$. The nonzero norms of $\beta^i-1$ for $1\le i\le2^{n/3}$ have total log absolute value $O_P(2^{2n/3})$ by summing $d\ln2+iH$. Their prime divisors cost a vanishing proportion. Both exclusions allow any fixed finite list of polynomials.

## Mean contribution of a fixed list

For each polynomial take an interval $I=[u,v]$ as above. Use all primes $q$ with $q/n\in I$. They are admissible in size eventually since $g(n)\to\infty$. For all but a vanishing proportion of the $n$-bit primes, none of these $q$ divides $p-1$. Indeed [Brun–Titchmarsh, Lemma 11.1](https://math.dartmouth.edu/~carlp/aks240817.pdf#page=36) and the prime number theorem bound the excluded proportion by $O(\sum_{un\le q\le vn,\ q\ {\rm prime}}1/q)=O_I(1/\ln n)$.

At each remaining prime every reduction $x$ of $\beta$ has a unique $`q`$th root $y$. By (6) this $y$ belongs to the desired interval. The power $y^q=x$ has rate at most $A_n/n<a$ and order above $p^{1/3}$. Hence $y$ contributes at least $(\ln q)/q$ since this weight decreases for $q\ge3$.

There is no duplication across the list after one more negligible exclusion. All tested polynomials $P_i(X^q)$ are irreducible for large $n$ and pairwise distinct. Equality would imply $d_i q=d_j q'$ with the primes larger than all listed degrees, forcing $q=q'$ and then $P_i=P_j$. Each nonzero pairwise resultant has log absolute value $O(n)$ by Hadamard's bound on the Sylvester matrix, since the row norms come from the fixed list. Excluding its prime divisors for all pairs costs only polynomially many primes. Within a polynomial and exponent, different $x$ give different $y$.

By the [prime ideal theorem, Theorem 8.9](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/12.0_pp_244_281_Further_discussion_of_the_Prime_Number_Theorem.pdf#page=24), the mean number of distinct reductions of $\beta$ tends to one in these dyadic intervals. Outside the fixed primes dividing the discriminant or the index of the power order these count degree-one prime ideals. Higher residue degrees contribute $O_P(2^{n/2})$ ideals, and all exclusions above cost $o(1)$ in the mean since the root count is at most $d$. Finally the prime number theorem with partial summation gives

~~~math
                 \sum_{\substack{un\le q\le vn\\q\ {\rm prime}}}
                       \frac{\ln q}{q}\longrightarrow\ln(v/u).
~~~

Sum over the fixed list and enlarge each $I$ to its open interval in (5) **after** taking the lower limit. This proves (1).

## A growing number of radical degrees at the same prime

To prove (2), choose $\beta$ by primitive descent and fix a closed interval $I$ as in (6). Choose $0<u<v$ and $0<\eta<1$ so $[u,(1+\eta)v]\subset I$. Write $g=g(n)$. For a fixed large constant $A\ge1$ set

~~~math
    D=g/A,\qquad U=n/D,\qquad
    \mathcal Q=\{q\ {\rm prime}:U\le q\le(1+\eta)U\}.
~~~

Use $j\in[uD,vD]$ and $q\in\mathcal Q$, so $jq/n\in I$. Take $A$ large enough that $F(t)<a$ whenever $0<t\le v/A$. Then $F(j/n)<a$. If $g=o(n)$, use $A=1$ instead, since $j/n\to0$ uniformly. In either case $D\to\infty$, the primes in $\mathcal Q$ are admissible in size for large $n$, and $U$ is at least any required fixed threshold by the choice of $A$ or by $U\to\infty$.

Fix a nonnegative integer $l$. Use primes splitting completely in the normal closure $E_l$ of $K(\zeta_{2^l},\beta^{1/2^l})$. By [Chebotarev](https://arxiv.org/pdf/1803.02823#page=1) they have positive proportion for fixed $l$. A fixed finite set of rational primes contains all ramification for every $l$, since the unit binomials for all conjugates and the roots of unity have unit discriminant away from two over the normal closure of $K$.

We use two restrictions on these splitting primes. The constants below are chosen **independently of $l$**.

1. By the [conditional divisor estimate (3)](many-multipliers-attaining-the-doubling-bound.md#a-supply-of-odd-factors-independent-of-the-number-of-layers), at least half the splitting primes eventually have, simultaneously for $0\le i\le l$, at least $cD/2^i$ integers $m\in[uD/2^i,vD/2^i]$ coprime to $p-1$, with $c>0$ independent of $l$. Indeed that estimate first fixes a cutoff $Z$ beyond the ramified primes, then bounds the sum of $1/r$ over primes $r>Z$ dividing $p-1$ by $3/Z$. Counting integers avoiding primes through $Z$ and removing the remaining multiples gives the claim for any $D\to\infty$.
2. We may lose at most another quarter of the splitting primes by requiring no $q\in\mathcal Q$ to divide $p-1$. For $U\to\infty$, Brun–Titchmarsh gives an unconditional exceptional proportion $O_\eta(1/\ln U)=o(1)$ since $q\le n$ eventually, and $l$ is fixed. On a bounded subsequence of $U$ only finitely many primes are involved. Each lies outside the ramified set for large enough $A$. The conditional density of $q\mid p-1$ is $1/(q-1)$ by Chebotarev, since every nontrivial subfield of $\mathbb Q(\zeta_q)$ ramifies at $q$ and $E_l$ is unramified there. The sum over the moving interval is $O_\eta(1/\ln U)$ by the prime number theorem, which is less than $1/8$ for $A$ sufficiently large. The finite family has uniform $o(1)$ errors on that subsequence. These two cases suffice by taking subsequences.

Discard also every $m$ with a prime factor in $\mathcal Q$. This removes at most

~~~math
                 \frac{vD}{2^i}\sum_{q\in\mathcal Q}\frac1q
                         \ll_\eta\frac{vD}{2^i\ln U}
~~~

choices at each $i$. With the same convention on $A$ this leaves at least $cD/2^{i+1}$ choices. Also $\sum_{q\in\mathcal Q}(\ln q)/q\ge\frac12\ln(1+\eta)$ by the prime number theorem. The exclusions for (6) and the order condition cost a vanishing fraction at fixed $l$.

At a remaining splitting prime fix one reduction $x$ of $\beta$. For each retained $m$ put $j=2^i m$. For every $q\in\mathcal Q$ the equation $y^{jq}=x$ has exactly $2^i$ solutions since $m q$ is coprime to $p-1$, $2^l$ divides $p-1$ and $x$ has a $`2^l`$th root. Each solution lies in the required rate interval by (6). Its $`q`$th power has order at least that of $x$ and rate at most $F(j/n)<a$ by reduction of the native support. Products $jq$ are distinct across the choices, since $q$ is the only prime factor in $\mathcal Q$ and $m$ is odd. Different products cannot share a solution since their nonzero difference has absolute value at most $n$ while the order of $y$ exceeds $p^{1/3}$.

Consequently each such prime has

~~~math
       W_p(a,b;g)\ \ge
         \ \sum_{i=0}^l \frac{cD}{2^{i+1}}\,2^i
                     \sum_{q\in\mathcal Q}\frac{\ln q}{q}
          \ \ge\ \frac{c\ln(1+\eta)}{4A}(l+1)g(n).
~~~

Choose $l$ so that the coefficient of $g(n)$ exceeds $C$, then let $n$ grow at this fixed $l$. A positive proportion of all primes remains. This proves (2).

For (3) put $g(n)=n/q_n$ for all sufficiently large $n$ and take $A=1$. The same proof supplies at least $c(l+1)g(n)/2$ distinct multipliers for **each** prime $q$ in $[q_n,(1+\eta)q_n]$ simultaneously. At fixed $q$ the $cD/2^{i+1}$ available $m$ at level $i$ give $2^i$ solutions each, and distinct $m,i$ give disjoint solutions by the order bound. Choose $l$ so $c(l+1)/2>C$. All exclusions of vanishing proportion still have vanishing proportion relative to the splitting set, since $l$ is fixed before taking $n\to\infty$. Its density may depend on $C$.
