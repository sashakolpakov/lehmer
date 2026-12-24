# Two prime samples and one later binary minimum

## A test on finite cyclic groups

For $p>2^{n-1}$ prime and $x$ of order at least $n$ in its multiplicative group put

~~~math
 \begin{aligned}
  A&=\sum_{i=0}^{n-1}\{0,x^i\},\quad S=\ln|A|,\quad s=S/n,\quad L=\ln(1/s),
  \\ T&=2S-\ln|A+x^n A|,\qquad B=\ln(|A+A|/|A|),
  \\ D_t&=S-\frac1t\ln\left|\sum_{i=0}^{n-1}\{0,x^{ti}\}\right|\qquad(t\ge2).
 \end{aligned}
~~~

Let $r(v)$ be the minimum log binary count **divided by $v$** for $v$-bit primes and multipliers of order at least $v$, using $v$ positions. Put

~~~math
                       N=n\,2^{\lceil 6\log_2\ln n\rceil}.
~~~

**Theorem.** Fix $`0<\delta\le1/3`$. There is a constant $`c_\delta>0`$ such that for every sufficiently large $n$,

~~~math
       \boxed{\displaystyle
         s^{2-\delta}\le c_\delta r(N)
         \quad\Longrightarrow\quad
         \ln\frac{|khA|}{|hA|}
               \ll_\delta \frac{s^\delta}{L}\,T\ln k
                 \quad (h\ge1,\ k\ge2).}                             \tag{1}
~~~

Here $h,k$ are integers and $hA$ is a sum of $h$ copies. In particular **every** stride $t\ge2$ satisfies

~~~math
                     D_t\ge T/3\gg_\delta B\,L/s^\delta .            \tag{2}
~~~

Indeed the powered list fits inside $tn$ consecutive positions. Pairing disjoint adjacent blocks of length $n$ saves $T$ per pair in the log count.

There are three useful consequences.

* With $\delta=1/3$ the loss factor $L/s^{1/3}$ holds whenever $s\le c(\ln\ln n/\ln n)^{9/5}$. More generally the sufficient exponent is $3/(2-\delta)$, which can be taken arbitrarily close to $3/2$ from above. The [previous threshold](a-logarithmic-factor-between-power-loss-and-doubling.md#the-finite-statement) had exponent two.
* At **every** [retained dyadic index](doubling-near-the-smallest-ordinary-binary-count.md#a-question-with-integer-comparisons) $n=2^j$ we have $r(N)\ge(1-o(1))r(n)$. Thus (1) with $\delta=1/3$ applies simultaneously up to $`s\le c\,r(n)^{3/5}`$. When $r(n)\to0$ this includes every fixed multiple of the minimum rate, irrespective of the speed of decay. It requires no smallness hypothesis on the two-block loss.
* Either (1) holds or the minimum at the single specified later length is smaller than $`s^{2-\delta}/c_\delta`$. This alternative uses only cardinalities and the two lengths, without a choice of an algebraic lift in its statement.

The first assertion uses $r(N)\gg(\ln\ln N/\ln N)^3$ by the [lift and degree lower bound](doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum), whose lower estimate works at each length. The second uses $`\log_2 N=j+O(\ln j)`$ in the retained comparison.

## The measure condition and the marked factor

Write $`h_n`$ for the least positive log Mahler measure of an algebraic unit of degree at most $n$. We prove (1) under the condition

~~~math
                            s^{2-\delta}\le c'_\delta h_n.           \tag{3}
~~~

Indeed $`r(N)\le h_n+O(n\ln N/N)`$ by [realizing a competitor at a prime](doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum) of $N$ bits and the elementary packing bound at that unit. The hypotheses hold since the log measure is bounded by an absolute constant, the log discriminant is $O(n\ln n)=o(N)$ and the log product of the norms excluding orders below $N$ is $O(nN+N^2)$. For the upper bound only reduction is needed. The error is $`o(h_n)`$ by the [uniform degree estimate (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution). This proves the claimed implication after reducing the constant. We work at sufficiently small $s$, guaranteed by the choice of $`c_\delta`$ since $r(N)\le\ln2$.

Use [the same lift (3)](a-logarithmic-factor-between-power-loss-and-doubling.md#a-recurrence-at-a-fraction-of-the-available-length) with nontorsion unit $\alpha$ reducing to $x$, and write $`X_0`$ for its parameter. Thus $`0<X_0\le S`$, $`X_0\ll T`$, the degree $d$ satisfies $`dL\ll X_0 s^{1/3}`$, and the length-$`v`$ binary log count at $\alpha$ is at most $`vs+O(X_0)`$ for $v\le n$.

Take $e$ maximal such that the minimal polynomial is $P(Z^e)$ for an integral $P$. Then $P$ is irreducible, $\beta=\alpha^e$ has degree $d/e$ and the $e$ rows modulo $e$ are independent over $\mathbb Q(\beta)$. Set $`X=X_0/e`$. The binary log count at $\beta$ through $v\le n/e$ is at most $vs+O(X)$ by taking $ev$ positions. In particular $X\gg Ls^{-1/3}$. No prime $q$ makes $P$ a polynomial in $Z^q$.

For a monic integer polynomial $U$ with unit constant term write $`d_U=\deg U`$, $`H_U=\ln M(U)`$ and $`E_U(w)`$ for the log covolume of its first $w$ shifts less $`wH_U`$. We use the [stable recurrence construction](a-logarithmic-factor-between-power-loss-and-doubling.md#a-recurrence-at-a-fraction-of-the-available-length) on $P$ at price $\lambda=\sqrt s$ and initial width $M=\lceil cX/s\rceil$ for a small fixed $c$. The proof there before separating the factors uses only the binary bound through $2M$, with the disjoint bases giving the factor $L$ from $m/D\gg s^{-1/2}$. It gives $M\le m\le 2M$ and a monic integral multiple $G$ of $P$ of degree $D$ with

~~~math
      W=m-D\asymp X/s,\qquad D\ll X/L,\qquad
      H_G\ll s,\qquad E_G(W)\ll X.
~~~

The shifts of $G$ fitting at $m$ minimize log determinant plus $\lambda$ times codimension among sublattices of the fitting multiples of $P$. Thus for every $P\mid U\mid G$ with $`E_U(W)=O(X)`$,

~~~math
   E_G(W)\le E_U(m-d_U)\le E_U(W)+O(Ds).                             \tag{4}
~~~

For the first inequality use $`H_G\ge H_U`$ and $`\lambda\ge H_U`$. For the second use concavity. The essential point is that only divisors keeping $P$ have to be tested.

## Choosing the primes before any deletions

Put $`Q=C_\delta Ls^{\delta-1}`$. For sufficiently large fixed $`C_\delta`$ we can retain $`\gg_\delta s^{\delta-1}`$ primes in $[Q,2Q]$ such that

1. at each retained $q$, raising to the $`q`$th power is injective on the distinct nontorsion roots of factors **not** of the form $U(Z^q)$,
2. for distinct exponents from the primes and one, the nontorsion powered root sets are disjoint.

For the first assertion use [the labelled edge bound (2)](many-distinct-factors-in-a-short-common-collision.md#the-primes-with-collisions-outside-full-substitutions). With $r$ distinct nontorsion factors it costs at most $`r+r\log_2(H_G/(rh_n))\ll H_G/h_n`$ primes. For the second use the [spanning forest of height ratios](a-logarithmic-factor-between-power-loss-and-doubling.md#averaging-with-repeated-and-distinct-factors), costing at most $2r$. By (3), $`H_G/h_n\ll s^{\delta-1}/c'_\delta`$. The prime number theorem supplies the list after fixing $`c'_\delta`$ small and then $`C_\delta`$ large. Equivalently one may take $`c'_\delta=1`$ during these estimates and then decrease the final cutoff to make $s$ sufficiently small. In particular $Qs=o(1)$ and $`QD/W=O_\delta(s^\delta)`$.

Call a factor **full** at $q$ when it is a polynomial in $Z^q$. The marked $P$ is never full. The problem is that even a single other factor can be full at all the primes in the list. We remove these factors at just $\lceil s^{-\delta}\rceil$ primes, and use the rest without simultaneous removal.

## What one deletion costs

We give the parameter checks for [deletion with the degree removed charged only once](a-quadratic-comparison-between-the-joint-and-ordinary-excess.md#charging-only-the-degree-removed). Use the [circle notation (6)](a-logarithmic-factor-between-power-loss-and-doubling.md#averaging-with-repeated-and-distinct-factors). Write $`\mathcal L_U`$ for the maximum at width $W$, $`\nu_U`$ for the optimizer and $`\delta_U`$ for the potential error. Thus

~~~math
 \begin{aligned}
   E_U(W)&\le\mathcal L_U=W\delta_U+\tfrac12\|\nu_U\|^2
                                     \le E_U(W)+d_U/2,
   \\ -m_0\delta_U&\le\mathcal B(\mu_U-\nu_U,z)
                                       \le (A_0-m_0)\delta_U
 \end{aligned}                                                        \tag{5}
~~~

for nonnegative density $z$ of mass $`m_0`$ and cap $`A_0`$. The latter follows since the error potential plus $`\delta_U`$ is nonnegative with integral $`\delta_U`$. We use zero data for the polynomial one. For coprime integral unit polynomials $U,V$,

~~~math
        \mathcal B(\mu_U,\nu_V)
              \le d_V H_U+d_U(H_V+\delta_V)-\ln|\mathop{\mathrm{Res}}(U,V)|.
~~~

Let $`P\mid S_0\mid G`$ and take a retained prime $q$. Write the nontorsion part of $`S_0`$ as $`A_1(Z^q)U`$, taking exactly the full factors in the first product. Let $`c_i`$ denote the multiplicity of the cyclotomic factor of order $i$ in $`S_0`$. Form $`A_2`$ by adjoining to $`A_1`$ multiplicity $`c_{qi}`$ at each order $i$. On orders prime to $q$ take the positive and negative parts of $`c_i-c_{qi}`$ for $`C_+,C_-`$, respectively. Put $`S'=U C_+`$. Comparing multiplicities gives

~~~math
            S_0 C_-=A_2(Z^q) S',\qquad P\mid S'\mid S_0,
          \qquad (q-1)d_{A_2}\le d_{S_0}-d_{S'}\le qd_{A_2}.           \tag{6}
~~~

Indeed $`d_{C_-}\le d_{A_2}`$. Both $S'$ and $`C_-`$ have injective powering on distinct roots, and they are coprime. We claim with $`Y_0=\mathcal L_{S_0}+D`$ that

~~~math
       \boxed{\displaystyle
         \mathcal L_{S'}+c_1 q(\mathcal L_{A_2}+L d_{A_2})
                     \le\mathcal L_{S_0}+O_\delta(Y_0/q).}             \tag{7}
~~~

Here and below positive constants can depend on $\delta$. If $`A_2=1`$ nothing changes.

For the proof write $`K_V=\mathcal L_V+d_V`$. Whenever $`d_V\le 2D`$ and $`H_V\ll s`$, disjoint unimodular power bases at a shorter width give $`E_V(W)\gg Ld_V`$ for nonconstant $V$. Indeed use $\lfloor s^{-1/2}\rfloor$ blocks of size $`d_V`$, subtracting at most $`O(s^{1/2}d_V)`$ for the measure term. Also for $`V=A_2`$ this bound holds at $w=\lfloor W/q^2\rfloor$ using $\lfloor s^{-\delta/2}\rfloor$ blocks, since

~~~math
        w/d_{A_2}\gg W/(qD)\gg_\delta s^{-\delta},\qquad
        \ln(w/d_{A_2})\gg_\delta\ln(W/d_{A_2}).
~~~

In particular $w\to\infty$ when $`A_2\ne1`$. By the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error), $`E_{A_2}(w)\gg_\delta K_{A_2}`$. The same comparison bounds $`E_V(2qW)\ll_\delta K_V`$ at the original width for all the polynomials just described.

The [powered layer inequality (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) at row length $2W$ bounds the sum of the layer excesses at $W$ by $`O(Y_0+DqH_{S_0})=O(Y_0)`$. The middle $q-2$ layers equal $`A_2`$ and the last equals $`A_2/C_-`$ by (6) and the single possible nonfull preimage. Thus

~~~math
                   K_{A_2}\ll Y_0/q,\qquad K_{C_-}\ll Y_0 .           \tag{8}
~~~

For the latter use [the quotient comparison (4)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) with $`\mu_{C_-}=\mu_{A_2}-\mu_{A_2/C_-}`$.

Use $`z_q`$ for pushforward under multiplication by $q$ on the circle and $`q^*z(x)=qz(qx)`$. By Fourier expansion $`\mathcal B(q^*z,y)=\mathcal B(z,y_q)`$ and $`\|q^*z\|^2=q\|z\|^2`$. For $`V=S',C_-`$ the [injective power estimate](a-logarithmic-factor-between-power-loss-and-doubling.md#the-interval-for-controlling-the-cyclotomic-part) gives

~~~math
           \|(\nu_V)_q\|^2\ll K_V+D .
~~~

Indeed the first layer contains the entire powered multiset. Its excess at $W$ is at most $`E_V(2qW)+qd_VH_V`$, and the extra potential cost $`qd_V\delta_V`$ is $`O(K_V)`$ since $qD/W=o(1)$.

Put $`Z_0=\|\nu_{S_0}-\nu_{S'}\|^2`$. Test (6) against $`\nu_{S'}`$, subtracting half its squared norm. The contribution from $`S_0`$ after subtraction is at most $`\mathcal L_{S_0}-Z_0/2`$ by (5), since cap minus mass is $W$. The $`C_-`$ contribution is at most $`d_{C_-}(H_{S'}+\delta_{S'})`$ by coprimality. For the subtracted pullback use (5) on $`A_2`$ and the pushforward bound. Together this gives

~~~math
    \mathcal L_{S'}+Z_0/2\le\mathcal L_{S_0}
       +O\left(Y_0/q+(D/W)\mathcal L_{S'}
                     +\sqrt{K_{A_2}(\mathcal L_{S'}+D)}\right).
~~~

By (8) first $`\mathcal L_{S'}\ll Y_0`$, then the error is $`O(Y_0/q+\sqrt{K_{A_2}Y_0})`$.

Now let $z$ optimize $`A_2`$ at $w$. The test $`q^*z`$ has cap $O(W/q)$ and mass at most $2D$. Test the identity $`\mu_{A_2(Z^q)}=\mu_{S_0}-\mu_{S'}+\mu_{C_-}`$ against this density. By (5), (8) and the pushforward estimate for $`C_-`$,

~~~math
       q E_{A_2}(w)
       \le\mathcal B(\mu_{A_2(Z^q)},q^*z)
       \ll \sqrt{qK_{A_2}Z_0}+\sqrt{K_{A_2}Y_0}+Y_0/q .
~~~

The upper errors cost $`O((W/q)(\delta_{S_0}+\delta_{C_-}))`$ and the lower error $`O(D\delta_{S'})`$. Thus $`qK_{A_2}\ll_\delta Z_0+Y_0/q`$. Substituting this into the preceding bound on $`\mathcal L_{S'}+Z_0/2`$ absorbs the square root at cost $`Z_0/4+O_\delta(Y_0/q)`$. The remaining quarter pays for the degree and energy in (7).

## A small sample for one comparison

Use (6) on any $`k_0=\lceil s^{-\delta}\rceil`$ retained primes in succession, starting with $G$. This fits since $\delta\le1/3$. Injectivity on nonfull factors persists under deletion. Let $`G_*`$ be the final divisor. By (7) and $`k_0/Q\ll_\delta s^{1-2\delta}/L\ll s^\delta/L`$ all intermediate maxima are $O(X)$, and

~~~math
       \mathcal L_{G_*}+c_3 L(D-d_{G_*})
                    \le\mathcal L_G+O(U_0),\qquad U_0=Xs^\delta/L .
~~~

The same bound holds on adjoining **any single further retained prime** to this list. All these products still contain $P$. By (4) and (5) each final divisor $V$ therefore satisfies

~~~math
 \begin{aligned}
      L(D-d_V)&\ll D+U_0,
      \\ E_{G_*}(W)&\le E_G(W)+O(D+U_0).
 \end{aligned}                                                       \tag{9}
~~~

Write $`G_*=F C`$ with $C$ cyclotomic and $F$ entirely nontorsion. Put $`f=d_F`$, $`a=d_C`$. At each sampled prime the map on distinct roots of $F$ is injective. At **every** retained prime the degree of its first powered layer is at least $`f-O((D+U_0)/L)`$. Indeed all nonfull factors survive a further deletion, and their distinct roots have distinct images. Their multiplicities are lower bounds on the corresponding maxima.

## Energy comparison on the sample

Assume $a>0$, as otherwise the cyclotomic terms below vanish. Set $`Y=E_C(W)`$, $b=\lfloor Ws^\delta\rfloor$, $v=W-b$, and $`Z=\mathcal L_F(v)`$, the maximum at width $v$. We have $Y\gg aL$ and $`E_C(b)\gg_\delta Y`$ by the block and width comparisons since $\ln(W/a)\ge L-O(1)$ and $\ln(b/a)\gg\ln(W/a)$. The same proof gives $`E_C(2qv)\ll Y`$. Take $`Z=\mathcal L_F(v)`$ with the same widths also when $a=0$.

The [two-energy calculation (7)–(10)](a-logarithmic-factor-between-power-loss-and-doubling.md#controlling-the-two-energies-together) now gives

~~~math
 \begin{aligned}
      Z+c_4Y&\le E_{G_*}(W)+D/2+
          O_\delta\left(\sqrt{Y\mathcal E}
                 +a Q(s+Z/v)+fY/v\right),
      \\ \mathcal E&=s^\delta(Z+X)+fQ(s+Z/v).
 \end{aligned}                                                       \tag{10}
~~~

For clarity, take the optimizer $\nu$ of $F$ at $v$. At each sample prime its pushforward has squared norm $`O_\delta(Z+X)`$ by the powered layer bound and injectivity. Indeed $`E_F(2qv)\ll Z+f`$, $`fqH_F\ll X`$ and $fqZ/v\ll Z$. The pairings for distinct primes are at most $O(fQ(s+Z/v))$ by the potential and resultant inequalities. Thus the squared norm of the mean is $`O_\delta(\mathcal E)`$ since $`1/k_0\le s^\delta`$. For $`C=\prod_i\Phi_i^{c_i}`$ use $`C'_q=\prod_i\Phi_i^{c_{qi}}`$. We have $`C(Z_1)\mid C(Z_1^q)C'_q(Z_1^q)`$ with quotient of degree $O(qa)$, and $`(q-2)E_{C'_q}(v)\le E_C(2qv)\ll Y`$. Testing this divisibility against $\nu$ as in [the cyclotomic calculation (11)](binary-min-entropy-modulo-small-ideals-and-the-frobenius-congruences.md#orders-divisible-by-the-averaging-prime) gives a lower bound on $`\mathcal B(\nu,\mu_C)`$. The quotient costs $O(aQ(s+Z/v))$. Replacing the two cyclotomic measures by optimizers at $v$ costs $O(fY/v)$. The mean pairing then costs $O(\sqrt{Y\mathcal E})$ and the correction costs $O(\sqrt{Y(Z+X)/Q})$, already included. Finally use $\nu$ plus the optimizer of $C$ at $b$ as a trial at $W$. The other mixed term is bounded below by $-a Z/v$, proving (10).

Since $QD/v\ll s^\delta$, $Qs=o(1)$ and $`E_{G_*}(W)\ll X`$, (10) first gives $Z+Y\ll X$ by absorption.

## All retained primes for the degree estimate

If $f$ is at most twice the degree error in (9), then $`f\ll(D+U_0)/L`$. Otherwise the first powered polynomial $`U_q`$ of $F$ at each retained prime has degree at least $f/2$. These polynomials are pairwise coprime and coprime to $F$, regardless of full factors.

Use the [Frobenius comparison](a-logarithmic-factor-between-power-loss-and-doubling.md#the-interval-for-the-frobenius-gain) at width $v$. In detail, the powered layer inequality gives $`E_{U_q}(v)\le E_F(2qv)+fqH_F\ll X`$. The optimizing densities $`\tau_q`$ there have squared norms $O(X)$ and potential errors $O(X/v)=O(s)$. For distinct retained primes their pairings are bounded above by $O(fQs)$. The determinant of multiplication by $F$ modulo $`U_q`$ is nonzero and divisible by $`q^{d_{U_q}}`$, since $`U_q`$ divides the polynomial with all powered roots counted with multiplicity, congruent to $F$ modulo $q$. Thus $`\mathcal B(\nu,\tau_q)\le O(fQs)-d_{U_q}\ln q\le-c_5 fL`$. Averaging over the entire list and using Cauchy–Schwarz gives

~~~math
         f^2 L^2\ll X(Xs^{1-\delta}+fLs^\delta).
~~~

As $(1-\delta)/2\ge\delta$, in both cases we have $`f\ll U_0+D/L`$.

Return to (10). By (9), (4) for $F$ and concavity,

~~~math
     E_{G_*}(W)\le E_F(W)+O(D+U_0)
                  \le Z+O(Xs^\delta+D).
~~~

Here $P\mid F$ and $`E_F(W)\le (W/v)E_F(v)=O(X)`$. Also $\mathcal E\ll Xs^\delta+fQs\ll Xs^\delta$ since $D\ll X/L$. Absorbing the square root and the terms with $a,Y$ gives $Y\ll Xs^\delta+D$. Therefore $`a\ll U_0+D/L`$. Adding $f$ and the deleted degree in (9) proves

~~~math
                     D\ll U_0+D/L,\qquad D\ll Xs^\delta/L .          \tag{11}
~~~

## Returning all the positions to the prime

For $G$ the dual determinant bound at width $m$ and the consecutive determinant ratios from that width follow by the [same optimality comparison](a-logarithmic-factor-between-power-loss-and-doubling.md#a-recurrence-at-a-fraction-of-the-available-length). In each of the $e$ rows the length $`n_i`$ is $\lfloor n/e\rfloor$ or $\lceil n/e\rceil$ and $`m/n_i\le 2c+o(1)`$. Thus with $c$ sufficiently small the [integer cube covering and volume argument](a-logarithmic-factor-between-power-loss-and-doubling.md#returning-to-ordinary-sums) applies to the binary reading $`\mathcal A_i`$ modulo $G$ on each row, with

~~~math
        \frac{|(k+1)h\mathcal A_i|}{|h\mathcal A_i|}
                      \le (103(k+1))^D .
~~~

The product of the $`\mathcal A_i`$ maps onto $A$ by evaluating at $x^e$ and multiplying the row values by the corresponding $x^i$. This is the restriction of an additive map since $G(x^e)=0$. Add a largest fiber over $hA$ to one lift for each value of $khA$ to obtain distinct values in the $(k+1)h$ multiple of the product. Consequently

~~~math
       \ln\frac{|khA|}{|hA|}\le eD\ln(103(k+1))
                          \ll_\delta X_0s^\delta(\ln k)/L.
~~~

This proves (1) since $`X_0\ll T`$.

## How often the finite test can fail

Suppose there is no uniform positive rate. Then $`h_m\to0`$ by the [fixed-unit criterion](counting-zeros-of-a-polynomial-of-two-row-ratios.md#a-zero-count-with-an-integer-limit). Fix $`1/(2-\delta)<\theta\le1`$ and $K>0$. Among the integers $j\le J$ there are at most

~~~math
             O_{\theta,K,\delta}(\ln(2J)\ln\ln(4J))                  \tag{12}
~~~

exceptions to the following assertion. At **every** integer length $`2^j\le n<2^{j+1}`$, every input with $s\le K r(n)^\theta$ satisfies the hypothesis of (1).

Indeed write $`H_j=h_{2^j}`$ and $`w_j=\lceil 6\log_2 j\rceil`$. The same prime realization argument as before gives $`r(n)\le H_{j-w_j}+O(j^{-5})\le2H_{j-w_j}`$ for all large $j$. For the opposite bound take $`v_j=\lceil 7\log_2 j\rceil`$ and use $`N\le2^{j+v_j}`$, hence $`r(N)\ge H_{j+v_j}`$ by the [one-in-sixty-eight lift](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) when the rate is small. This last lower bound also holds for large $j$ when the rate is above the fixed threshold, since $`H_{j+v_j}\to0`$.

Failure of the hypothesis somewhere in the block therefore forces

~~~math
       H_{j+v_j}\ll_{\delta,K} H_{j-w_j}^{\theta(2-\delta)} .
~~~

For all sufficiently large such $j$, the positive quantity $`\ln(1/H_i)`$ increases by at least a fixed factor greater than one over $`[j-w_j,j+v_j]`$. It is nondecreasing in $i$ and $O(\ln(2J))$ through $`J+v_J`$ by the degree lower bound. Thus a disjoint collection of these intervals has size $O(\ln\ln(4J))$. A maximal disjoint collection accounts for all exceptions within distance $O(\ln(2J))$ of its selected indices, proving (12).

The estimate does not exclude arbitrarily slow decay of $r(n)$. In particular (1) is compatible with small log doubling relative to the loss $T$, and the uniform exponential bound remains open.
