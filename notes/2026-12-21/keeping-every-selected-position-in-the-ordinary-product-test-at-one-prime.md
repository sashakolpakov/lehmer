# A bound for every mask at a prime in the ordinary product test

## Keeping the entire support on selected positions

Let $p$ be an odd prime of bit length $n$, and let $`x\in\mathbb F_p^\times`$ have order greater than $\sqrt p$. For $I\subset[0,n)\cap\mathbb Z$ set

~~~math
   S(I)=\ln\left|\left\{\sum_{i\in I}b_i x^i:b_i\in\{0,1\}\right\}\right|,
       \qquad S_n=S([0,n)),\qquad s=S_n/n .
~~~

For $s$ sufficiently small put $\sigma=10^6s$. In the integer kernel of this width-$`n`$ reading, minimize $`\ln\det M+\sigma(n-\mathop{\mathrm{rank}}M)`$ over sublattices $M$, taking greatest rank at a tie. Use the Euclidean covolume in the span. Let $D$ be the codimension of this minimizer and $F$ the primitive gcd of its polynomial rows, normalized to have positive leading coefficient. The [common divisor argument](../2026-12-19/all-earlier-entropies-and-the-full-common-measure-in-one-binary-reading.md#projection-and-the-common-divisor) gives $F(x)=0\bmod p$, unit end coefficients, $1\le\deg F\le D$ and $`0<H=\ln M(F)<\sigma`$, where $M(F)$ is Mahler measure.

**Theorem.** At every such input, simultaneously for all $I$ of size $m$ contained in an interval of length $L\le n$,

~~~math
 \boxed{\displaystyle
    S_n\ge S(I)+(n-L)H
          +\frac D2\ln\frac1\sigma-D\ln(1+m/D)-O(D).}                 \tag{1}
~~~

In particular,

~~~math
 \boxed{\displaystyle
                S_n\ge S(I)+(n-L)H-O(m\sqrt{s}).}                    \tag{2}
~~~

All constants are absolute. The earlier [entropy estimate (1)](../2026-12-19/all-earlier-entropies-and-the-full-common-measure-in-one-binary-reading.md) retains the entropy of a suffix with bounded digit covariance. Here we retain the log number of **all** distinct values. The logarithmic cost in (1) uses the number of selected sites, even when their span $L$ is much larger.

## The two short counts at the original prime

In the [ordinary product problem](one-product-inequality-for-ordinary-subset-sums-at-every-fixed-stride.md) take $n=(K+1)N$, writing $`Y_a(y)`$ for the number of distinct binary sums of $1,y,\ldots,y^{a-1}$. Suppose

~~~math
  b=\frac1N\ln\frac{Y_N(x)Y_N(x^K)}{Y_n(x)}>0,\qquad
  \delta=\ln 2-b .
~~~

For all sufficiently large $K$ at **every** such prime, with no exceptions,

~~~math
 \boxed{\displaystyle
 b\le\min\left\{\frac{\ln Y_N(x)}N-H,
                  \ \frac{\ln Y_N(x^K)}N-KH\right\}+O(K^{-1/2}).}       \tag{3}
~~~

More precisely,

~~~math
          KH+\frac D N\left(\tfrac12\ln K-\ln(1+N/D)-C\right)
                          \le\delta.                                 \tag{4}
~~~

In particular $KH\le\delta+O(K^{-1/2})$ and, for any fixed $`0<a<1/2`$,

~~~math
       KH+\left((1/2-a)\ln K-C\right)\frac D N
                             \le\delta+K^{-a}.                        \tag{5}
~~~

The parameter $H$ charges every factor of the gcd with multiplicity. The term $D$ includes even the excess codimension above $\deg F$. This gives a bound directly at the input alongside the [degree and measure bounds for an algebraic example](the-cost-of-every-powered-order-in-the-ordinary-product-test.md#the-direct-degree-and-measure-bounds).

Indeed $`S_n<2N\ln2`$ ensures $\sigma\ll 1/K$. Apply (1)–(2) to the first $N$ sites and then the $N$ sites with stride $K$ in a block of length $KN$. This gives (3), and using just the first mask in (1) proves (4). Use $\ln(1+N/D)\le a\ln K+N/(DK^a)$ to get (5).

## Proof of the bound for every mask

By translation invariance of $S(I)$ we may place $I$ in the last $L$ positions. Let $P$ have $D$ orthonormal rows perpendicular to the minimizing span and let $J$ be the image of the modular kernel under $P$. Use the lower triangular matrix $T$ of width $n$ from the series

~~~math
           \prod_{F(\beta)=0,\ |\beta|<1}
                       \frac{1-z/\beta}{1-\bar\beta z},
~~~

counting multiplicities. Let $`T_L`$ denote its lower right block of size $L$. Use

~~~math
        Z=T\,\mathop{\mathrm{diag}}(I_{n-L},T_L^{-1}),\qquad
        \Sigma=PZZ^{\mathsf T}P^{\mathsf T}.
~~~

The [cut covariance comparisons (2)–(4)](../2026-12-19/all-earlier-entropies-and-the-full-common-measure-in-one-binary-reading.md#the-covariance-at-an-arbitrary-cut) with suffix length $L$ give

~~~math
 \begin{gathered}
   \sqrt{\det\Sigma}\le e^{-(n-L-D)H},\qquad
   \|\Sigma^{-1/2}Pe_i\|\le8\sqrt\sigma\quad(n-L\le i\lt n),
   \\ \|\Sigma^{-1/2}PTe_i\|\le 5e^H\sqrt\sigma,\qquad
   \|(T-I_n)e_i\|^2\le 3\sigma\quad(0\le i\lt n).
 \end{gathered}                                                      \tag{6}
~~~

Here the second line uses $PTT^{\mathsf T}P^{\mathsf T}\preceq e^{2H}\Sigma$. These inequalities require neither the division of $n$ by $K+1$ nor a choice of law on the last positions.

Take the [triangular rounding theorem (2)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#the-matrix-rounding-theorem) at

~~~math
        \begin{pmatrix} T&0
             \\ \Sigma^{-1/2}PT/(100\sqrt\sigma)&I_D\end{pmatrix}.
~~~

The squared column norms below the diagonal are at most $`3\sigma+25e^{2H}/10000<67/3200`$. For any input $(v,0)$ with $`\|v\|_\infty\le1/32`$ the resulting signs $w$ on the first $n$ positions satisfy

~~~math
             \|\Sigma^{-1/2}P(w-v)\|_\infty\le5100\sqrt\sigma .
~~~

Replace the signs on $I$ by all possible sign words. This gives $e^{S(I)}$ distinct residues by the affine change from bits, and all new readings in the quotient $\mathbb R^D/J$ are within the image of

~~~math
     \mathcal K=\sqrt\sigma\,\Sigma^{1/2}[-5100,5100]^D
                             +P_I[-2,2]^m
~~~

of $Pv\bmod J$, where $`P_I`$ takes columns in $I$. Each residue determines a single point of this quotient since equal readings differ by a kernel vector.

Let $v$ be uniform in $[-1/32,1/32]^n$ conditioned on $`\|Pv\|\le\sqrt D/16`$. The [projected cube bound](../2026-12-19/all-earlier-entropies-and-the-full-common-measure-in-one-binary-reading.md#counting-the-support-by-rounding-only-the-prefix) says that $Pv\bmod J$ has density at most $`C_1^D`$ for Euclidean volume on the quotient. For every fixed residue the probability that its quotient point lies within the indicated set is at most $`C_1^D|\mathcal K|`$, since reduction cannot increase volume. Summing over all residues of full sign words gives

~~~math
                        e^{S(I)}\le e^{S_n} C_1^D|\mathcal K| .         \tag{7}
~~~

No measurable choice of rounded signs is needed.

Apply $\Sigma^{-1/2}/\sqrt\sigma$ to $\mathcal K$. The result is a sum of $D+m$ segments, each of length at most $10200$ by (6). The [zonotope formula](the-radial-contribution-and-the-largest-folded-minor.md#statements) and Hadamard give

~~~math
       |\mathcal K|\le \sigma^{D/2} e^{-(n-L-D)H}
                      10200^D\binom{D+m}D .
~~~

This proves (1) by (7). To obtain (2), the loss in (1) is at most $`D\ln(C_2\sqrt\sigma(1+m/D))`$. For small enough $s$ this is at most $`C_2 m\sqrt\sigma`$ by $\ln z\le z-1$ and $`C_2\sqrt\sigma\le1`$.

## Discriminants forced by simultaneous violations

At the same original bit length $n=(K+1)N$ suppose $`K\in\mathcal J\subseteq\{2,\ldots,K\}`$ and

~~~math
         b_*=\min_{q\in\mathcal J}
               \frac1N\ln\frac{Y_N(x)Y_N(x^q)}
                                    {Y_{(q+1)N}(x)}>0 .
~~~

We give a necessary condition using one polynomial at each such input. In this section take the greater threshold $\sigma'=2\cdot10^6/\sqrt K$ in the lattice minimum at $n$ and denote the resulting gcd by $F'$ and its log measure by $H'$. Take **any** irreducible factor $`P_0`$ of $F'$ vanishing at $x$ modulo $p$, and let $\alpha$ be one of its roots. It is nontorsion, since a cyclotomic polynomial of degree at most $n$ gives order at most $2n^2$ by $\varphi(r)^2\ge r/2$. Write $`P_q`$ for the minimal polynomial of $\alpha^q$, $`d_q=\deg P_q`$, and

~~~math
       H_q=\ln M(P_q),\qquad
       \mathcal D_q=d_q\ln d_q-\ln|\mathop{\mathrm{disc}}P_q| .
~~~

For all sufficiently large $K$, uniformly at all these primes, one has

~~~math
 \boxed{\displaystyle
       \frac{\mathcal D_q}{2N}\ge b_*+qH'-H_q
                       -O\left(\frac{\ln\ln K}{\ln K}\right)
                     \quad(q\in\mathcal J\cup\{1\}).}                 \tag{8}
~~~

Here $`H_q=qH_1d_q/d_1\le qH'`$. In particular if $`b_*`$ stays bounded away from zero as $K$ grows, **every** powered degree in the list must satisfy $`d_q\ln d_q\ge(2b_*-o(1))N`$. For a power that preserves the degree this gives the additional bound

~~~math
    \frac1N\ln[\mathbb Z[\alpha]:\mathbb Z[\alpha^q]]
       \le\frac{\mathcal D_1}{2N}-b_*-q(H'-H_1)
                         +O\left(\frac{\ln\ln K}{\ln K}\right) ,
~~~

by the discriminant formula for a suborder. The support on the algebraic side can be strictly larger than the support at the prime in this argument.

To prove (8), first note that (1) holds with the new threshold throughout the proof, replacing $D,H,\sigma$ by the parameters at that threshold. More generally it holds at any width $w\le n$ with a sufficiently small threshold $`\lambda\ge10^6 S_w/w`$, and (2) has error $O(m\sqrt\lambda)$. Indeed the [projection argument](../2026-12-19/all-earlier-entropies-and-the-full-common-measure-in-one-binary-reading.md#projection-and-the-common-divisor) needs the minimizer at $\lfloor w/2\rfloor$ to be nonzero, which follows since $`\lambda\lfloor w/2\rfloor>48 S_w`$. It needs $`e^{(2w-2)\lambda}<p`$ and the order cutoff, both still true here. All subsequent matrix and density estimates use only this small threshold.

Apply the analogue of (4) at $n$ with $\tfrac12\ln K$ replaced by $\tfrac14\ln K$ and an adjusted absolute constant. As in (5) use $\ln(1+N/D')\le(\ln K)/8+N/(D' K^{1/8})$, where $D'$ is the new codimension. It follows that

~~~math
      d_q\le d_1\le D'\ll N/\ln K,\qquad
      KH'\le\ln2+O(K^{-1/4})<1.                                     \tag{9}
~~~

For $q\in\mathcal J$ with $q\ge\sqrt K$ use the same threshold at width $w=(q+1)N$, admissible since $`S_w\le S_n<2N\ln2`$. The [nesting of the minimizing lattices](the-full-fitting-lattice-at-twice-the-minimum.md#widths-with-equal-codimension) under zero padding implies that $F'$ divides the gcd at $w$. The latter log measure is therefore at least $H'$. Use (2) at $w$ with the first $N$ positions, to get

~~~math
          \frac{\ln Y_N(x^q)}N\ge b_*+qH'-O(K^{-1/4}).                \tag{10}
~~~

For smaller $q$ and for $q=1$, the left side is at least $`b_*`$ by inclusion of the other short count in the full count. Since $qH'\le1/\sqrt K$, (10) still holds.

Every algebraic equality at $\alpha^q$ reduces to one at $x^q$. Thus $`\ln Y_N(x^q)`$ is bounded above by the log support at $\alpha^q$. By the [weighted upper bound (9)](the-radial-contribution-and-the-largest-folded-minor.md#an-upper-bound-with-the-radial-factors),

~~~math
    \ln Y_N(x^q)\le NH_q+\tfrac12\mathcal D_q
               +O\!\left(d_q\ln(2+N/d_q)
                   +d_q\ln(2+(\mathcal D_q)_+/d_q)\right).            \tag{11}
~~~

For this upper bound the weaker hypothesis $`H_q\le1`$ suffices, as follows directly from the proof there. The folded distances are at most one, their sum is at most two, and the volume upper bound from the first $`d_q`$ columns does not require rounding. The disjoint pair estimate uses only $`H_q=O(1)`$. Thus (9) allows the application here. If $`\mathcal D_q\ge 4N`$, (8) is immediate since $`b_*\le\ln2`$ and $`qH'<1`$. Otherwise the error in (11) is $O(N\ln\ln K/\ln K)$ by (9). Comparing with (10) proves (8).

These are necessary bounds for a violation. They do not rule out small measures and simultaneously large discriminant deficits at varying degrees.
