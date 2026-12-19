# Simultaneous failure of the one-class test at a single multiplier

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$ and $x\in\mathbb F_p^\times$. An integer $k\ge2$ is eligible if $x^k$ has order at least $n$. A **witness** at $k$ consists of coefficients $`b_j\in\{-1,0,1\}`$ satisfying

~~~math
        \sum_{j=0}^{kn-1}b_jx^j=0,\qquad
        \sum_{i=0}^{n-1}b_{ki}x^{ki}\ne0 .
~~~

Call an eligible $k$ a failure if there is no witness. This is the [one-class test](one-residue-class-of-one-zero-sum-and-the-exact-cutoff.md#finite-group-question). We use the same $x$ for different $k$.

Write $T_k$ for the set of possible values of the second sum when the first vanishes, allowing zero. Thus an eligible failure has $`T_k=\{0\}`$.

**Unconditional conclusion.** For every fixed $0<\varepsilon\le1$ there is a constant $c_\varepsilon>0$ such that for all sufficiently large $n$, at every prime of $n$ bits and every $x$ of order at least $n$, there are $\gg_\varepsilon (\ln n)/\ln\ln n$ distinct eligible integers $k$ with

~~~math
   \boxed{\displaystyle
       68\le k\le (1+\varepsilon)\ln n,\qquad
       \ln |T_k|\ge\exp\!\left(c_\varepsilon(\ln n)^{1/3}\ln\ln n\right).}
                                                                      \tag{1}
~~~

This gives witnesses with many distinct nonzero values in the marked class. For $K=\lfloor(1+\varepsilon)\ln n\rfloor$ and $x$ of order at least $Kn$, one can require all these $k$ to be prime. Alternatively one can require all of them to lie in the last half of $[1,K]$ without requiring primality.

The choice of $k$ can depend on $x$. The bound grows with the bit length, and the existence of one fixed $k$ giving the witness at every eligible input remains open.

## How much degree is available after simultaneous failures?

For an integer $K\ge2$ let

~~~math
      L_K=\mathop{\mathrm{lcm}}(1,\ldots,K),\qquad
      D_K=\min\{\deg\eta:\eta\text{ a nontorsion algebraic unit},
                                      \ \ln M(\eta)<(\ln2)/K\},
~~~

with $D_K=\infty$ for the empty set. There are absolute constants $c,C>0$ with the following properties for all sufficiently large $K$.

* If every $k$ from $\lceil K/2\rceil$ through $K$ is a failure at one $p,x$, then

~~~math
     \boxed{\displaystyle
             n\ge c L_K K^{1/3}(\ln K)D_K.}                          \tag{2}
~~~

* Conversely, at every bit length satisfying

~~~math
     \boxed{\displaystyle
             n\ge C K L_K D_{K+1}\ln n,\qquad n\ge2,}                 \tag{3}
~~~

some prime and one $x$ of order at least $Kn$ give failures at **every** $2\le k\le K$.

In particular these simultaneous failures for arbitrarily large $K$ are equivalent to vanishing infimum of the positive log measures. Under that hypothesis let $N_K$ be the first bit length at which all $2\le k\le K$ fail together. Then

~~~math
 \begin{aligned}
   \ln N_K &\ge \ln L_K+\ln D_K+\tfrac13\ln K+\ln\ln K-O(1),
   \\ \ln N_K &\le \ln L_K+\ln D_{K+1}+O(\ln(K+\ln D_{K+1})).
 \end{aligned}                                                       \tag{4}
~~~

For the upper bound choose $n$ of order $A\ln(2A)$ with $A=K L_K D_{K+1}$ and a sufficiently large constant. Both lines also hold for the first bit length from which simultaneous failures occur at every length. The [prime number theorem](https://arxiv.org/abs/2204.01980) gives $\ln L_K\sim K$.

## Refining the classes over a common shorter interval

Write $S_j(z)$ for log support of the ordinary binary readings on the first $j$ powers starting at one. For a mask $J$ use $S_J(z)$ for the analogous count there. A failure at $k$ implies both statements below.

~~~math
       k S_n(x^k)\le\ln p,\qquad
       \text{every signed relation on the first }kn\text{ sites
                       splits modulo } k.                           \tag{5}
~~~

Splitting means that each residue class gives zero separately. Indeed the class zero vanishes by failure. Subtract that class and divide by $x$ to repeat the argument with trailing zeros. This gives the splitting. Taking differences of binary words then gives injectivity of the sum on the product of the $k$ classes, proving the count. This is the [peeling argument](one-residue-class-of-one-zero-sum-and-the-exact-cutoff.md#recovering-all-classes-by-peeling-off-just-the-first-one).

More generally suppose a set $\mathcal K$ of failures has least element $a$ and greatest element $K$. Write

~~~math
     L=\mathop{\mathrm{lcm}}(\mathcal K),\quad r=L/K,\quad
        y=x^K,\qquad m=\lfloor an/K\rfloor .
~~~

A signed relation on the first $m$ powers of $y$ uses exponents of $x$ below $an$. Thus for every $k\in\mathcal K$ it splits on the exponent indices of $y$ modulo $k/\gcd(k,K)$. Apply the next split to each of the resulting signed relations. The final partition consists of the residue classes modulo $r$, since this is the lcm of those moduli.

There are $\min(m,r)$ occupied classes and each gives at least two values. Hence

~~~math
       \min(m,r)\ln2\le S_m(y)\le S_n(y)\le(\ln p)/K<(n/K)\ln2 .
~~~

We have $n/K>1$ by $S_n(y)\ge\ln2$, and $m>n/K$ since $a\ge2$. Therefore $L<n$. Put $t=\lfloor m/r\rfloor=\lfloor an/L\rfloor$. Each class has at least $t$ sites. By the product count again,

~~~math
     \boxed{\displaystyle
              L\lt n,\qquad S_t(y^r)\le S_m(y)/r<(n/L)\ln2.}            \tag{6}
~~~

For the entire interval $\lceil K/2\rceil\le k\le K$ we have $L=L_K$. Every integer through $K$ has a multiple in that interval, by taking its largest multiple at most $K$. Thus even the first assertion of (6) forces a witness at an eligible member whenever all are eligible and $L_K\ge n$.

## One lift retaining the strict cutoff and all masks

Assume $a\ge K/2$. Put $\rho=S_n(y)/n<(\ln2)/K$. We will use one nontorsion unit $\beta$ reducing to $y$ with

~~~math
 \begin{aligned}
        H(\beta)&=\ln M(\beta)<(\ln2)/K,
        \\ S_J(\beta)&\le S_J(y)+O\!\left(|J|(\ln K)/K^2\right)
                                     \qquad(J\subseteq[0,n)).
 \end{aligned}                                                       \tag{7}
~~~

The strict bound and the mask estimate must hold for the same lift. Here is their joint justification.

Use the [single polynomial for all shorter words](counting-word-growth-at-all-integer-ratios.md#one-polynomial-for-all-the-shorter-words) at rate $\rho$. This gives a monic polynomial $F$ with unit constant term, of degree $1\le f\ll n\rho$, at a projection threshold $s\ge\ln(1/\rho)$. Choose a root $\beta$ of an irreducible factor of $F$ vanishing at $y$ as there. It is a nontorsion unit. The full log count modulo $F$ at length $n$ is at most $S_n(y)+f\rho$ by (10)–(11) there. In particular $S_n(\beta)/n=o(1)$. By the [triangular Gaussian comparison and the binary volume bound](a-single-collision-or-bounded-expansion-at-one-fixed-stride.md#the-exact-cost-of-the-fixed-cutoff), $H(\beta)<0.011$ and $S_j(\beta)\ge jH(\beta)$ at every width. Now [overlap on the first independent positions of the remainder ring](the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#keeping-the-gain-from-overlapping-windows) gives

~~~math
        S_n(y)+f\rho\ge(n-f)H(\beta)+f\ln(3/2)>nH(\beta).
~~~

More precisely $\ln(3/2)-H(\beta)>\rho$, so $nH(\beta)<S_n(y)$.

For the mask estimate, in one modular fiber on $J$ subtract a fixed word, pad to the projection width, and project off the minimizing span. The differences have norm at most $\sqrt{|J|}$ and the projected kernel on the projected coordinate space has rank at most $|J|$. Its rank-$`i`$ sublattices have determinant at least $e^{si}$. Equal projections imply equal remainders. Thus the [mask projection count](a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection) bounds the log number of values at $\beta$ in this fiber by $40|J|s e^{-2s}$. This is $O(|J|\rho^2\ln(1/\rho))$, giving (7).

## The relative norm keeps the smaller degree

Take $`J=\{0,r,\ldots,(t-1)r\}\subseteq[0,m)`$ and $\gamma=\beta^r$. From (6)–(7),

~~~math
         S_t(\gamma)\le(n/L)\ln2+O(t(\ln K)/K^2)\ll n/L ,
               \qquad t\asymp K n/L.                               \tag{8}
~~~

Let $d'=\deg\gamma$. The first $\min(t,d')$ powers are independent, so $d'\ll n/L$ for large $K$. In particular $R=t/d'\gg K$. Apply the [degree-uniform fourth-root bound (1)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md). It bounds the negative log of the largest atom, hence also the log support, from below. We get

~~~math
      n/L\gg S_t(\gamma)\gg
                  (d')^{3/4}t^{1/4}(\ln R)^{3/4},\qquad
             d'\ll \frac{n}{L K^{1/3}\ln K}.                          \tag{9}
~~~

The strict measure bound in (7) applies to $\beta$. To keep it at degree at most $d'$, put $E=\mathbb Q(\beta)$, $E'=\mathbb Q(\gamma)$, $e=[E:E']$ and

~~~math
                          \eta=N_{E/E'}(\beta).
~~~

This is a nontorsion unit since $\eta^r=\gamma^e$. Over each embedding of $E'$, take the positive part of the sum of the log moduli of the $e$ extensions applied to $\beta$. It is at most the sum of their positive parts. Summing over all embeddings gives

~~~math
      [E':\mathbb Q(\eta)] H(\eta)\le H(\beta)<(\ln2)/K .
~~~

Thus $D_K\le\deg\eta\le d'$, proving (2). The proof also works if the power preserves degree. In that case $e=1$, $\eta=\beta$ and the degree estimate (9) already applies to $\beta$ itself.

There is an extra restriction on degree preservation. The rate in (8) is $O(1/K)$, so as in the proof of (7), $H(\gamma)\le S_t(\gamma)/t\ll 1/K$. Since $eH(\gamma)=rH(\beta)$ by grouping embeddings, we obtain $H(\beta)\ll e/L$. If $e=1$ and $L=L_K$, this implies

~~~math
                     K\le(3+o(1))\ln\ln n .
~~~

Indeed the [degree lower bound for log measure](../2026-12-18/one-short-orbit-and-the-exact-exponential-threshold.md#a-comparison-at-every-bit-length) and $\deg\beta\le n$ give $L_K\ll(\ln n)^3$, and $\ln L_K\sim K$.

## Keeping track of possible nonzero values

Fix positive integers $a\le K$. Take any nonempty collection $\mathcal C$ of integers between $a$ and $K$, with minimum at least two, and let $L$ be their lcm. For $t=\lfloor an/L\rfloor\ge1$ we have

~~~math
    \boxed{\displaystyle
         L S_t(x^L)\le \ln p+(L-1)\max_{k\in\mathcal C}\ln|T_k|.}       \tag{10}
~~~

This bound uses no order assumption. Start with one mask on the first $an$ powers of $x$ and refine it by classes modulo each $k\in\mathcal C$ in turn. When the current modulus is $R$, starting at one, the next modulus is $`R'=\mathop{\mathrm{lcm}}(R,k)`$. Each nonempty parent class splits into at most $R'/R$ nonempty children.

For one parent split into $l$ children, the product of the children's binary counts is at most the parent's count times $|T_k|^{l-1}$. Fix the parent's sum and reveal the children's partial sums in increasing order of their residues modulo $k$. After fixing all previous ones, any two choices at the next residue $j$ come from two completions with equal total on the remaining children. Subtract those remaining words. Every exponent is at least $j$ and less than $an\le kn$, so shifting back by $j$ gives a signed relation on the first $kn$ sites. The difference of the two current sums divided by $x^j$ belongs to $T_k$. Comparing with one fixed choice leaves at most $|T_k|$ possibilities. The last child is determined by the total.

There are at most $R$ parents. Thus this refinement raises the sum of the log counts by at most $(R'-R)\ln|T_k|$. The increments of the modulus telescope to $L-1$. The initial count is at most $p$ and the final $L$ classes each have at least $t$ sites. This proves (10).

### Choosing the size of the last classes

Write $B=\ln n$, $a=\lceil\varepsilon B/8\rceil$, $b=\lfloor(1+\varepsilon/2)B\rfloor$, $K=\lfloor(1+\varepsilon)B\rfloor$, and

~~~math
        G=\exp(c_\varepsilon B^{1/3}\ln B),\qquad q=\mathop{\mathrm{ord}}_p(x).
~~~

Suppose $q\ge an$. Then the lcm of all $k\in[a,K]$ for which $\ln |T_k|<G$ is at most $n/G$, with the empty lcm equal to one. Indeed if it were larger, list these $k$ in any order and stop just before the running lcm exceeds $n/G$. Each step increases the lcm by a factor at most $K$. Thus this nonempty initial list has lcm $L$ satisfying

~~~math
            n/(KG)\lt L\le n/G,\qquad
             aG/2\le t=\lfloor an/L\rfloor\le aKG\lt n .
~~~

The order of $x^L$ is at least $q/L\ge t$. By the [all-prime binary theorem (2)](the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) and the [degree bound for log measure](../2026-12-18/one-short-orbit-and-the-exact-exponential-threshold.md#a-comparison-at-every-bit-length), for an absolute $c_0>0$,

~~~math
           S_t(x^L)\ge c_0 t\left(\frac{\ln\ln t}{\ln t}\right)^3
                           \ge 8t/a .
~~~

The last step holds on choosing $c_\varepsilon$ sufficiently small. Uniformly over the displayed range of $t$ we have $\ln t\sim c_\varepsilon B^{1/3}\ln B$ and $\ln\ln t\sim(\ln B)/3$. In particular $L S_t(x^L)\ge4n$. But (10) gives an upper bound below $n\ln2+LG\le n(\ln2+1)$, a contradiction.

When $q\ge bn$, every $k$ from $a$ through $b$ is eligible. The log product of the primes in that interval is $(1+3\varepsilon/8+o(1))B$ by the prime number theorem. Those with $\ln|T_k|<G$ contribute at most $\ln(n/G)$. Each remaining prime contributes at most $\ln K$, proving the claimed lower bound on their number. When $q\ge Kn$ the last half of $[1,K]$ consists of eligible strides and has lcm $L_K>n/G$. Deleting a member from the interval lowers the log lcm by at most $\ln K$. Hence reducing the lcm to at most $n/G$ requires at least $\gg_\varepsilon B/\ln B$ deletions, proving the last-half assertion.

### Handling shorter orders and ineligible choices of the stride

We first record a consequence of a small $T_k$ for an eligible $k$ with $a/2\le k\le K$. If $\ln|T_k|<G$, apply (10) with just this $k$ and starting width $kn$, so $t=n$. It gives

~~~math
               S_n(x^k)\le(\ln p)/k+G\le(1+o(1))n(\ln2)/k
~~~

since $G=n^{o(1)}$. The [one in sixty-eight cutoff](the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) gives a nontorsion unit $\theta$ reducing to $x^k$ with degree $d\le S_n(x^k)/0.38=O_\varepsilon(n/B)$ and $H(\theta)\le S_n(x^k)/n$. Write $g=\gcd(q,k)$. The nonzero integer norm of $\theta^{q/g}-1$ is divisible by $p$. Consequently

~~~math
        (n-1)\ln2<\ln p\le d\ln2+(q/g)H(\theta),
            \qquad \frac{q}{nkg}\ge1-o(1).                            \tag{11}
~~~

The error tends to zero uniformly for the indicated $k$ at fixed $\varepsilon$.

Put $A=q/n\ge1$. The case $A\ge b$ is settled. If $A<a$, at least $\gg_\varepsilon B/\ln B$ primes $k$ in $[2a,K]$ do not divide $q$, since the log product of these primes is $(1+3\varepsilon/4+o(1))B$ whereas $\ln q\le B+\ln a$. Each such $k$ is eligible, with $A/(kg)\le1/2$, so (11) forces $\ln|T_k|\ge G$.

Suppose $a\le A<b$. Take $c=\lceil32/\varepsilon\rceil$. If $q$ has a prime divisor at most $c$, take all the multiples $k$ of that divisor in $[3A/4,A]$. There are $\gg_\varepsilon B$ of them, all eligible and satisfying $A/(kg)\le2/3$, which suffices by (11).

Otherwise $c$ is coprime to $q$. Consider all primes

~~~math
                   (b+K)/(2c)\le\ell\le K/c .
~~~

There are $\gg_\varepsilon B/\ln B$ of them, all below $a\le A$ for large $n$. When $\ell\nmid q$, take $k=c\ell$. It is coprime to $q$, hence eligible. We have $A/(kg)\le 2b/(b+K)$, bounded away from one for fixed $\varepsilon$. When $\ell\mid q$, take $k$ to be the largest multiple of $\ell$ at most $A$. Then $A/2<k\le A$, so $k$ is eligible and $A/(kg)\le2/\ell$. Each choice satisfies (1) by (11). They are distinct since the product of any two primes in the displayed range exceeds $K$ for large $n$. This proves (1) at all the claimed orders.

## Simultaneous failures in the opposite direction

Assume (3), so $D_{K+1}$ is finite. Among nontorsion units of degree at most $D_{K+1}$ choose $\delta$ of least log measure $h$. It exists by coefficient finiteness in bounded degree and bounded measure, and $h<(\ln2)/(K+1)$. Put $d=\deg\delta$, $E=\mathbb Q(\delta)$ and $L=L_K$. Take $\xi^L=\delta$. Then $X^L-\delta$ is irreducible over $E$. A proper monic factor of positive degree $j<L$ would give a unit $v\in E$ by multiplying its roots. Since $v^L=\delta^j$, the sum of the positive log moduli over the embeddings of $E$ gives $[E:\mathbb Q(v)]H(v)=jh/L<h$, contradicting minimality.

Consequently $F=\mathbb Q(\xi)$ has degree $D=Ld$ and $H(\xi)=h$. For every $k\mid L$ we have $[F:\mathbb Q(\xi^k)]=k$. Indeed the degree of $\xi^k$ over $E$ is at most $L/k$, the degree of $\xi$ over $\mathbb Q(\xi^k)$ is at most $k$, and their product is $L$ since $\delta=(\xi^k)^{L/k}$.

### Finding a prime in the specified bit length

We need a degree-one reduction of $F$ for $2^{n-1}<p<2^n$. The [moving prime ideal estimate](../2026-12-18/a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md#a-median-degree-in-the-finite-experiment) applies, including the possible exceptional zero. Here are the details of uniformity. By (3), $D\ln n\le n/(CK)=o(n)$ as $K\to\infty$. The absolute field discriminant $\Delta$ is bounded by $D^D e^{2Dh}$ by Hadamard on the power basis of $\xi$, so $\ln(\Delta D^D)=o(n)$.

Apply [Thorner and Zaman, Theorem 1.1 and (1.4)](https://arxiv.org/pdf/1803.02823#page=2) to the identity extension $F/F$. At both $X=2^n$ and $X/2$ the prime ideal count has relative error $o(1)$ against the main term
$`M(s)=\mathop{\mathrm{Li}}(s)-\theta\mathop{\mathrm{Li}}(s^\sigma)`$,
where the correction is absent or $\theta=\pm1$ and $\sigma$ is the possible exceptional zero. Indeed both $\ln X/\ln(\Delta D^D)$ and $\ln X/D$ tend to infinity uniformly.

In the subtractive case put $u=1-X^{\sigma-1}$. Then $M(X)\ll u X/\ln X$ by integration from $X^\sigma$ to $X$ when $\sigma\ge1/2$, and by the usual logarithmic integral bound for smaller $\sigma$. Also $M(X)-M(X/2)\gg u X/\ln X$ by integrating $(1-s^{\sigma-1})/\ln s$ over the dyad. The numerator there is at least $1-\sqrt{1-u}\ge u/2$. Without subtraction the same bounds hold for $u=1$. Thus the relative errors stay negligible after differencing. By the Stark bound (1.4) in that paper,

~~~math
              1-\sigma\gg(D^D\ln\Delta+\Delta^{1/D})^{-1}
                            \ge \exp(-o(n))
~~~

when the correction is present. Hence $u\ge\exp(-o(n))$. There are at least $2^{n-o(n)}$ prime ideals in the dyad and $O(D2^{n/2})$ with residue degree greater than one. This proves the required existence.

### One reduction for all the digits and strides

Reduce $\xi$ at such a prime and put $x=\bar\xi$. For any signed polynomial $P$ on the first $Kn$ sites with $P(\xi)\ne0$,

~~~math
          \ln |N_{F/\mathbb Q} P(\xi)|
           \le D\ln(Kn)+Kn h
           < (n-1)\ln2<\ln p .
~~~

Indeed $K\le n$, so the first term is at most $2n/(CK)$ by (3), while $Kn h<n\ln2-n(\ln2)/(K+1)$. Taking $C$ sufficiently large gives the strict inequality since $n/K\to\infty$. Thus any signed relation at $x$ on those sites holds at $\xi$. In particular $x$ has order at least $Kn$ by testing $X^j-1$.

For each $2\le k\le K$, split a relation of length $kn$ at $\xi$ as $\sum_{j<k}\xi^j P_j(\xi^k)=0$. The degree $k$ just proved implies $P_j(\xi^k)=0$ for every $j$. Reducing back gives vanishing of every part at $x$, while the order ensures eligibility for every $k$. This proves (3).
