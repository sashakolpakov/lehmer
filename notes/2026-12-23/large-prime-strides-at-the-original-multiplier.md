# Large prime strides at the original multiplier

## A constraint on all short relations in one prime cycle

Let $p$ be an odd prime, $`N=\lceil\log_2p\rceil`$ and $`\mathop{\mathrm{ord}}_p(x)\ge N`$. Write

~~~math
     S_n(z)=\ln\#\left\{\sum_{j\in J}z^j:J\subseteq[0,n)\right\},
         \qquad s=S_N(x)/N,\qquad Q(r)=2^{14}r^3\ln r .
~~~

The same count will be used at algebraic numbers. An integer relation at $z$ is a nonzero polynomial $F\in\mathbb Z[T]$ with $F(z)=0$. Its cost is $`\|F\|_1`$, counting individual signed terms. We cancel opposite terms at each site. A relation is primitive if no nonempty proper selection of its signed terms is a relation. Write $g(F)$ for the gcd of all differences between occupied exponents, taken positive. All relations used below have at least two occupied exponents.

**Theorem.** For absolute $`c,s_0>0`$, suppose $`s\le s_0`$. Put

~~~math
                     B=\exp(c\ln(1/s)/s).
~~~

There is **one integer** $1\le e\ll Ns/\ln(1/s)$ with the following properties, simultaneously for every integer $2\le r\le B$.

1. Every primitive relation $F$ at $x$ with cost at most $r$ and degree at most $cN/s$ satisfies

~~~math
       \boxed{\displaystyle
          e\mid g(F),\qquad
          q\mid g(F)/e\ \Longrightarrow\ q\lt Q(r)
                    \quad\text{for primes }q.}                       \tag{1}
~~~

2. At the **same prime**, the multiplier $y=x^e$ satisfies

~~~math
        \boxed{\displaystyle
            S_N(y)/N\le s+B^{-1},\qquad \mathop{\mathrm{ord}}_p(y)>cN/s .} \tag{2}
~~~

For every positive integer $a$ with a prime divisor $q\ge Q(r)$, the multiplier $y^a$ admits **no** integer relation of cost at most $r$ and degree at most $cN/(as)$. In particular if $a\le c/s$, this holds on the entire original $N$-site list, where also $`S_N(y^a)/N\le a(s+B^{-1})`$ and $`\mathop{\mathrm{ord}}_p(y^a)\ge N`$.

These are implications for every low-count input. Neither the prime nor the original word length needs to be selected from an auxiliary sequence. The degree restriction on $F$ in (1) is on the polynomial after any initial monomial has been removed.

For example (1) gives a positive growth test with **no need to find** $e$. If two primitive relations of cost at most $r$ on the $N$ sites have different valuations of their support gcds at some prime $q\ge Q(r)$, then

~~~math
                         s\gg\frac{\ln\ln(3r)}{\ln(3r)} .              \tag{3}
~~~

In particular at any fixed cost this implies exponential growth. Indeed the valuations would both equal $`v_q(e)`$ if the theorem applied. If $`s\le s_0`$ and $r>B$, then $\ln r>c\ln(1/s)/s$. Split at $s=1/\sqrt{\ln(3r)}$ to obtain (3), reducing the absolute constant for bounded $r$.

## Removing the hypothesis on conjugate quotients

Let $\delta$ be a nontorsion algebraic unit whose minimal polynomial has gcd one among its positive exponents. We claim that for **every** prime $q\ge Q(r)$,

~~~math
      F(\delta^q)\ne0\qquad
            (0\ne F\in\mathbb Z[T],\ \|F\|_1\le r).                 \tag{4}
~~~

Here there is no degree bound. Distinct conjugates of $\delta$ may differ by a root of unity.

First put $K=\mathbb Q(\delta^q)$ and $t=[\mathbb Q(\delta):K]$. We have $t\le q$. Equality would make the minimal polynomial of $\delta$ equal to that of $\delta^q$ evaluated at $T^q$, by degrees. Thus $`t<q`$. Put $`\xi=N_{\mathbb Q(\delta)/K}(\delta)`$ and choose integers $u,v$ with $ut+vq=1$. Since $\xi^q=(\delta^q)^t$, the unit

~~~math
                    \gamma=\xi^u(\delta^q)^v\in K
~~~

satisfies $\gamma^q=\delta^q$. Therefore $\mathbb Q(\gamma)=\mathbb Q(\gamma^q)=K$. This ensures the degree equality needed in the Frobenius step at $q$.

Write $d=[K:\mathbb Q]$, $H=\ln M(\gamma)$, $h=H/d$. Suppose $F(\gamma^q)=0$ and take a primitive vanishing part with initial monomial removed, giving $G$. The [gap and descent argument](one-prime-power-to-remove-short-relations.md#descent-and-the-short-interval) up to and including $G(\gamma)=0$ uses only the degree equality at $q$. More explicitly,

~~~math
            H\le h\deg G\le R=r\ln r/q\le 2^{-14}/r^2 .
~~~

The first inequality uses $\deg G\ge\deg(\gamma^q)=d$, and the second follows by bounding each gap by $\ln r/(qh)$ using the norm. The minimal polynomials of $\gamma$ and $\gamma^q$ agree modulo $q$. Hence $G(\gamma)\in q\mathbb Z[\gamma]$ and its absolute norm is at most $`(r\exp R)^d<q^d`$, forcing zero.

We must still check the phase estimate, since the powers $\gamma^j$ may have smaller degrees $`d_j`$. Partition the conjugates of $\gamma$ into classes by root-of-unity quotients. The products over these classes are conjugate algebraic units, since Galois acts transitively and the classes have equal size. No two products have torsion quotient, since each product is a root of unity times a common power of a representative. The log measure of one product is exactly $H$, since all members of a class have the same modulus. Let $f$ be the number of classes, the degree of such a product. For every $j\ne0$ we have $`d_j\ge f`$, since coincident $`j`$th powers must come from the same class.

Apply [inequality (2) for the class product](one-prime-power-to-remove-short-relations.md#an-angular-estimate-uniform-in-the-power) to get

~~~math
                    \frac{\ln(2d_j)}{d_j}\le
                    \frac{\ln(2f)}f\le108H\le108R .
~~~

Here $f\ge2$ by nontorsion and the unit property. The reflected discriminant estimate in that proof now applies to the $`d_j`$ conjugates of $\gamma^j$, each counted equally often among embeddings of $K$. For $`0<|j|h\le R`$ it gives

~~~math
    \left|\mathbb E_\sigma\frac{\sigma(\gamma^j)}{|\sigma(\gamma^j)|}\right|
        \le 2R+\sqrt{4R+2(1+\ln d_j)/d_j}\le23\sqrt R .
~~~

Divide $G(\gamma)=0$ by a term with largest absolute coefficient. The constant becomes one, and all other powers have $`0<|j|h\le R`$ and coefficients bounded by one. Replacing the powers by their unit phases gives an expression of expected modulus at least $1-23r\sqrt R$. Its expected modulus is also at most $4rR$, since pointwise the error is at most $r\min(1,\exp(a)-1)\le2ra$ for $`a=\deg G\,|\ln|\sigma(\gamma)||`$, and $\mathbb E a=2h\deg G$. This contradiction proves (4). The claim persists for every multiple of $q$ by substitution.

## The same prime and the same length

Use the [doubled-width lift](how-primitive-returns-control-the-early-chance-of-a-half-matching.md#short-returns-in-the-prime-cycle). It supplies a nontorsion algebraic unit $\beta$ reducing to $x$, with degree $D\ll Ns/\ln(1/s)$ and log measure $`H_0\ll s`$. We will also use

~~~math
                      S_N(\beta)\le S_N(x)+N/B .                       \tag{5}
~~~

Indeed the lift annihilates the minimizing lattice at width $2N$ and threshold $t\gg\ln(1/s)/s$. Within one fiber at $x$, pad the binary words by zeros and subtract a fixed word in the fiber. Equal projections off the minimizing span have equal values at $\beta$. The [projection count at the end of the common factor argument](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection) bounds the number of projected differences by $\exp(40Nt e^{-2t})$, since they have norm at most $\sqrt N$ and the projected coordinate space has dimension at most $N$. This gives (5) for small enough $c$.

Let $e$ be the gcd of the positive exponents of the minimal polynomial of $\beta$. Write this polynomial as $P(T^e)$, so that $P$ is irreducible and $\delta=\beta^e$ has minimal polynomial $P$. It has degree $D/e$, log measure $`H_0`$ and reduces to $y=x^e$. The degree ratio makes $1,\beta,\ldots,\beta^{e-1}$ independent over $\mathbb Q(\delta)$.

For either pair $(z,\theta)=(x,\beta)$ or $(y,\delta)$, any integer polynomial of cost at most $B$ and degree at most $cN/s$ vanishes at $z$ if and only if it vanishes at $\theta$. Indeed reduction gives one direction. For the other, the absolute norm of the value at $\theta$ is at most

~~~math
             B^D\exp(cN H_0/s)\le \exp(O(c)N)\lt p
~~~

on choosing $c$ sufficiently small. Vanishing after reduction makes this integer norm divisible by $p$. This also proves the order bound in (2) by testing $T^j-1$. We take $`s_0`$ small enough that $B\ge2$ and $c/s\ge1$.

Now split a primitive relation at $x$ by exponents modulo $e$. After lifting, each part vanishes separately by independence, so it does so after reduction as well. Primitivity forces all exponents into a single class. If the resulting gcd divided by $e$ has a prime factor $q\ge Q(r)$, removing the initial monomial gives a relation at $\delta^q$, contrary to (4). This proves (1). Applying the norm argument to $F(T^a)$ at $y$ followed by (4) proves the exclusion at $y^a$.

For the count, let $`n_b`$ be the number of original sites in residue class $b$ modulo $e$. Splitting into these classes at $\beta$ gives an exact product of the counts by independence. Concatenating intervals of the same lengths at $\delta$ gives an upper bound by that product. Hence

~~~math
          S_N(y)\le S_N(\delta)\le\sum_{b=0}^{e-1}S_{n_b}(\delta)
                     =S_N(\beta)\le S_N(x)+N/B .
~~~

Finally $`S_N(y^a)\le S_{aN}(y)\le aS_N(y)`$ by keeping a sublist and by concatenation. This proves (2) and all claims about the common multiplier.

## Partitioning the original sites

For each $2\le r\le B$, take a prime $q\ge Q(r)$. Partition the original positions $j=b+e l$ with $`0\le b<e`$ by the color $l\bmod q$. We may permute the colors independently for each $b$. **Every color class is free of nonzero integer relations of cost at most $r$**, with the original weights $x^j$.

Indeed a relation would contain a primitive one after cancellation. Its exponents lie in one class modulo $e$ by (1), and their common color then gives $q\mid g(F)/e$, contrary to (1). The same argument works with any number of colors $a$ not dividing the [universal divisor](a-universal-divisor-for-the-gcd-of-a-primitive-return.md#one-common-multiplier-at-the-original-prime), by using $l\bmod a$.

For example, on a largest class of size $M\ge N/q$, all subsets of size at most $\lfloor r/2\rfloor$ have distinct sums, since any collision gives a relation of cost at most $r$. Thus

~~~math
          \exp(Ns)\ge\sum_{j=0}^{\min(M,\lfloor r/2\rfloor)}
                                        \binom Mj .
~~~

The partition holds simultaneously for the entire list. At fixed $r$ this last estimate alone gives only polynomial growth.
