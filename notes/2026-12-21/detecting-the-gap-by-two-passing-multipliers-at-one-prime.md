# Detecting the gap by two passing multipliers at one prime

Fix sufficiently large integers $A,b$ and put $\rho=(\ln 2)/b$. Use the [short binary partition test (1)](abel-and-tauberian-limits-for-the-degrees-of-small-binary-partitions.md) with

```math
                  D=j!,\qquad v=D^{A\lceil\sqrt D\rceil},
                         \qquad m=v^2 .
```

At an $m$-bit prime $p$ write $`W_p`$ for the set of multipliers $x$ of order at least $m$ with the following properties. The binary sums on $1,x,\ldots,x^{v-1}$ have at most $e^{\rho v}$ distinct values. The differences of binary words giving equal sums span a rational space of dimension $v-D$.

Use this **same set** for every power of two $4\le k\le D$. Average over all $m$-bit primes and put

```math
 \begin{aligned}
       C_D(k)&=\mathbb E_p\#\{(x,y)\in W_p^2:y^{2D}=x^{2Dk}\},
       \\ K_D&=\max\big(\{0\}\cup\{k=2^r:4\le k\le D,\ C_D(k)\ge 1/2\}\big).
 \end{aligned}                                                        \tag{1}
```

Write $H(\alpha)=\ln M(\alpha)$ and let $h$ be its infimum over nontorsion algebraic units.

**Theorem.** For each fixed power of two $k\ge4$, as $j\to\infty$,

```math
 \begin{aligned}
     kh\ge\rho &\quad\Longrightarrow\quad C_D(k)=0
                                      \quad\text{eventually},
     \\ kh<\rho &\quad\Longrightarrow\quad C_D(k)\gg_{k,\rho}\tau(D_{\rm odd})\to\infty .
 \end{aligned}                                                        \tag{2}
```

Here $`D_{\rm odd}`$ is the largest odd divisor of $D$, and $\tau$ counts positive divisors. Consequently

```math
   \boxed{\displaystyle
   \lim_{j\to\infty}K_{j!}=
          \sup\big(\{0\}\cup\{k=2^r:r\ge2,\ kh<\rho\}\big).}            \tag{3}
```

In particular uniform exponential growth of the ordinary subset sums is equivalent to boundedness along **any infinite subsequence** of $`K_{j!}`$, at this one fixed threshold. We use here the [equivalence of the positive gap and uniform growth](abel-and-tauberian-limits-for-the-degrees-of-small-binary-partitions.md#propagation-with-the-same-threshold). When $h=0$ in fact $`C_D(k)\to\infty`$ for each fixed dyadic $k\ge4$. The test uses ordered pairs at the same prime. It requires no estimate on the number of different units with measure below $\rho$.

## The upper cutoff is uniform in the exponent

By the [rank and count theorem (7)–(8)](the-degree-at-the-salem-cutoff-of-one-binary-partition.md#a-shorter-test-using-counts-and-ranks), at large $D$ each passing multiplier comes from a nontorsion unit of degree $D$ and log measure at most $\rho$. This inequality is strict. The product of the expanding conjugates up to sign is an algebraic unit equal to the Mahler measure, and its $`b`$th power cannot be two.

Take a pair counted in (1). Choose lifts $\alpha,\gamma$ of $x,y$ in an algebraic closure of $`\mathbb Q_p`$ by choosing roots of their two minimal polynomials separately. Indeed the roots are integral and their reductions give the full root multisets of the reduced polynomials. This gives a common residual prime on $L=\mathbb Q(\alpha,\gamma)$, where $[L:\mathbb Q]\le D^2$. The integer norm of

```math
                       \gamma^{2D}-\alpha^{2Dk}
```

is divisible by $p$. If nonzero, its log absolute value is at most

```math
 [L:\mathbb Q]\left(\ln2+2H(\gamma)+2kH(\alpha)\right)
               \le D^2(\ln2+2(1+D)\rho)<\ln p .
```

Here each conjugate of each lift occurs $[L:\mathbb Q]/D$ times in the norm. The difference must vanish, so $\gamma/\alpha^k$ is a root of unity and $H(\gamma)=kH(\alpha)$ by summing over the same embeddings. Therefore $`kh<\rho`$ for **every** pair, uniformly for $1\le k\le D$.

## Two units giving full radical degrees

Suppose $`kh<\rho`$. Take a nontorsion unit of log measure below $\rho/k$. In its field choose a unit $\lambda$ of minimum positive log measure, breaking ties by least degree. This is possible by finiteness in bounded degree and bounded measure, from the elementary coefficient bounds. Set $K=\mathbb Q(\lambda)$, $d=[K:\mathbb Q]$. Two properties will be useful.

* Every positive power $\lambda^a$ generates $K$. Otherwise the norm of $\lambda$ to $\mathbb Q(\lambda^a)$ would be a nontorsion unit of smaller degree and log measure at most $H(\lambda)$. Indeed the conjugates over this field differ by roots of unity, so the norm is a positive power of $\lambda$ times a root of unity. Summing log positive parts over embeddings gives the measure bound.
* For every $a\ge1$, $X^a-\lambda$ is irreducible over $K$. If a root has degree $`e<a`$, its norm $z$ down to $K$ satisfies $z^a=\lambda^e$. The nontorsion unit $z$ would have $H(z)\le eH(\lambda)/a$, contrary to minimality.

Let $F=K(i)$, $`\delta=[F:K]\in\{1,2\}`$. Choose a generator $\omega$ of the group of roots of unity of power-of-two order in $F$ and write $w$ for its order. We have $w\ge4$ and $w/2=\varphi(w)\mid\delta d$. Define

```math
                    \eta=\omega\lambda^{k/\delta}.
```

Because $\eta^w$ generates $K$ and $\omega$ generates $F$ over $K$, we have $\mathbb Q(\eta)=F$. Summing over the embeddings of $F$ gives $`H(\eta)=kH(\lambda)<\rho`$.

We claim that every $X^a-\eta$ is irreducible over $F$. The power of two $k/\delta$ is divisible by two. Thus a square root of $\eta$ in $F$ would give a square root of $\omega$ there, contrary to its maximal order. If $\ell$ is an odd prime, $\omega$ is an $`\ell`$th power in $F$ and $\ell$ is coprime to $k/\delta$. An $`\ell`$th root of $\eta$ in $F$ would therefore give an $`\ell`$th root of $\lambda$ in $F$ by Bézout. Its degree over $K$ would be $\ell$, impossible since $\delta\le2$.

To pass from primes to all exponents, assume $X^a-\eta$ irreducible and $\xi^a=\eta$. If $X^\ell-\xi$ is reducible over $F(\xi)$ for a prime $\ell$, a root of degree below $\ell$ gives an $`\ell`$th root of $\xi$ in $F(\xi)$ by the norm and Bézout. Its norm to $F$ then makes $(-1)^{a+1}\eta$ an $`\ell`$th power in $F$. Since $-1$ is an $`\ell`$th power there even at $\ell=2$, this contradicts the prime tests. Induction starting at $a=1$ proves the claim.

## A simultaneous pair at degree D

For every sufficiently large $j$, $n=D/(\delta d)$ is an integer. Take any two roots

```math
             \alpha^{\delta n}=\lambda,\qquad \gamma^n=\eta .
```

The two degree assertions above give $\deg\alpha=\deg\gamma=D$. All radicals above every base conjugate occur, giving $H(\alpha)=H(\lambda)$ and $H(\gamma)=H(\eta)$. In addition,

```math
              (\gamma/\alpha^k)^n=\omega,\qquad
                          nw\mid 2D .                                \tag{4}
```

Thus every simultaneous conjugate of this pair satisfies the equation of (1).

In fact we obtain at least $`\tau(n_{\rm odd})`$ disjoint Galois orbits of ordered pairs. Write $`n=2^u n_{\rm odd}`$. For every divisor $a$ of $`n_{\rm odd}`$ we can make the order of $\gamma/\alpha^k$ exactly $2^u w a$. To do so, take a root of unity of order $2^u w$ whose $`n`$th power is $\omega$. Such a choice exists since the $`2^u`$th power maps these primitive roots onto the primitive $`w`$th roots and the remaining exponent is odd. Multiply by any primitive $`a`$th root to obtain $\zeta$ and set $\gamma=\zeta\alpha^k$. Then $\gamma^n=\eta$ as required. These orders distinguish the orbits, and
```math
            \tau(n_{\rm odd})\ge
                     \frac{\tau(D_{\rm odd})}{\tau(d_{\rm odd})}
```
by $`D_{\rm odd}=n_{\rm odd}d_{\rm odd}`$ and submultiplicativity.

For large $D$ each degree-one reduction of either coordinate passes the test. For a coordinate $\beta$, the nonzero norm of $\beta^a-1$ for $`1\le a<m`$ has log absolute value at most $`D\ln2+aH(\beta)<\ln p`$, giving the order condition. For any binary difference at width $v$, a nonzero value has log absolute norm at most $`D\ln(2v)+vH(\beta)<\ln p`$. The partition therefore transfers unchanged. The [uniform rank bound (6)](a-uniform-width-for-the-rank-of-the-binary-relations.md#a-smaller-width-for-rank) gives codimension $D$, and the [norm packing estimate](the-degree-at-the-salem-cutoff-of-one-binary-partition.md#a-shorter-test-using-counts-and-ranks) gives log count at most $`vH(\beta)+D\ln(8v)<\rho v`$ by fixed positive slack.

## Averaging the simultaneous orbit

Let $\mathcal L$ be the joint splitting field of the two coordinates and $\Omega$ the union of the selected orbits of ordered pairs under its Galois group. Its size is at most $D^2$. We use the following estimate at **both** endpoints of the prime dyad. The degree $N$ of $\mathcal L$, its root discriminant and the logarithm of its absolute discriminant $\Delta$ are bounded by fixed powers of $D$, with constants allowed to depend on the starting units. Indeed over the fixed splitting fields of $\lambda,\eta$ we need at most the $`D`$th roots of unity and one radical of degree dividing $D$ above each of a fixed number of conjugates. At each step the derivative of the relative minimal polynomial divides $D$ times a unit, by the monic factorization of $X^a-z$ with $a\mid D$ and $z$ a unit. Thus each step adds at most $\ln D$ to the log root discriminant by the discriminant tower formula. The bounds descend to subfields, as in the [derivative estimate (9)](the-prime-fraction-of-one-radical-family.md#passing-to-primes-with-a-growing-degree).

Consequently [Cojocaru, Fouvry and Murty, Theorem 2.4](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/25D6EF9E08627D9EC8BE29188F4B84D8/S0008414X00025438a.pdf/div-class-title-the-square-sieve-and-the-lang-trotter-conjecture-div.pdf#page=7) applies at $X=2^{m-1},2^m$. Indeed $\ln X$ dominates $N(\ln\Delta)^2$ and the errors after division by $X/\ln X$ are smaller than $D^{-M}$ for every fixed $M$. The possible real-zero term uses an exponential saving with exponent at least a constant times $\ln X/\max(\Delta^{1/N},\ln\Delta)$, and the other error uses $\sqrt{(\ln X)/N}$ with at most a polynomial prefactor. Apply this also to the full group to normalize by the prime count. Summing the dyadic estimates for the upper level sets of the fixed-point count on $\Omega$ costs at most a factor $D^2$. Thus its prime average is its group average plus $o(1)$. The group average is $`\tau(n_{\rm odd})`$ by orbit counting.

The two individual polynomial discriminants have absolute values at most $`D^D e^{2(D-1)\rho}<p`$ by Hadamard on Vandermonde rows. Thus all primes in the dyad are unramified, and distinct coordinate roots reduce distinctly. For any prime above $p$ the Frobenius-fixed pairs in $\Omega$ therefore give distinct ordered pairs in $`\mathbb F_p^2`$. They pass by the preceding section and satisfy (1) by (4). It follows that

```math
          C_D(k)\ge\tau(n_{\rm odd})-o(1)
                   \ge\frac{\tau(D_{\rm odd})}{\tau(d_{\rm odd})}-o(1).
```

Here $d$ is fixed and $`\tau(D_{\rm odd})`$ tends to infinity already by the powers of three dividing $j!$. This proves (2). Together with the uniform upper cutoff it proves (3).
