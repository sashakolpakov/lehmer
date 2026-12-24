# One binary collision that changes across a coset

## A test with two ordinary words

At bit length $n$ choose any prime $r$ with

~~~math
       \frac{\sqrt n}{2\ln n}\le r\le\sqrt n,\qquad
                      f=\frac{\sqrt n}{r}\longrightarrow\infty .
~~~

Use the [prime cosets](two-exceptions-in-a-coset-of-prime-order.md#the-minimum-over-cosets). For each $n$-bit prime $p$ take all $b$ for which

~~~math
      \mathop{\mathrm{ord}}_p(b)>p^{1/2-(\ln n)^2/\sqrt n},
      \qquad C=\{x\in\mathbb F_p:x^r=b\}
~~~

has $r$ members, all squares. One may discard up to $2^n\exp(-\sqrt n(\ln n)^2)$ primes at each tested length.

**Uniform exponential binary growth is equivalent to the following assertion.** For some fixed $c>0$, at infinitely many lengths, every remaining coset admits two binary words of length at most $cn$ that agree at one member and disagree at another. In polynomial form their difference must satisfy

~~~math
        F\in\mathbb Z[Z],\qquad \deg F\lt cn,\qquad
        F_i\in\{-1,0,1\},\qquad
        \boxed{0\lt\#\{x\in C:F(x)=0\}\lt r}.                     \tag{1}
~~~

Here $`F_i`$ denotes a coefficient, and evaluations on $C$ are modulo $p$. Equivalently $F$ has a root in $C$ but its remainder modulo $Z^r-b$ is nonzero over the prime field.

One may prescribe any fixed number $k\ge1$ of roots where the words must agree and require disagreement outside fewer than $\epsilon r$ roots, for any fixed $0\lt\epsilon\le1$, allowing $c$ to depend on $k,\epsilon$. One may also relax (1) by allowing all integer coefficients of modulus at most $R=\lceil e^{\sqrt n}\rceil$. Even with these digits the fixed linear bound remains open.

## Separating almost all the roots at once

Put $`A_{m,B}(b)=\sum_{i=0}^{m-1}\{0,\ldots,B\}b^i`$ for positive integers $B,m$. For $`U=A_{m,B}(b)`$ a word of length $mr$ has readings on $C$ of the form

~~~math
                   x\longmapsto\sum_{j=0}^{r-1}a_j x^j,
                                  \qquad a\in U^r .
~~~

Every vector occurs, since the $r$ residue classes of positions use independent digits. If two different vectors agree at one root, they disagree somewhere in $C$ by the degree bound $r-1$. Subtract their words. Conversely any polynomial satisfying the last condition in (1) with width $mr$ and coefficient bound $B$ arises this way, by splitting each signed digit into its positive and negative parts.

For $k\lt s\le r$, agreement at any prescribed $k$ roots and disagreement outside fewer than $s$ roots follow as soon as

~~~math
                         |U|^s>p^k\binom rs.                         \tag{2}
~~~

Indeed one fiber on the prescribed roots has size at least $`|U|^r/p^k`$. Fix one vector in it. At any specified $s$ roots at most $`|U|^{r-s}`$ vectors agree with this one, since the last $r-s$ coordinates determine the first $s$ by Vandermonde inversion. A union bound gives the second vector. At $s=r,k=1$ the condition is just $`|U|^r>p`$.

Under uniform growth $`\ln|A_{n,1}(b)|\ge\delta n`$ for an absolute $\delta>0$ eventually, since $b$ has order at least $n$. Splitting that full word into blocks gives $`\ln|A_{m,1}(b)|\ge\delta n/\lceil n/m\rceil`$. Take $`m=\lceil c_0 n/r\rceil`$ and $s=\lceil\epsilon r\rceil$. Then $`s\ln|U|\ge(\epsilon c_0\delta-o(1))n`$, whereas $\ln\binom rs=o(n)$. Choosing $`c_0`$ sufficiently large proves the binary assertion with the prescribed roots.

## The longest delay with larger digits

Write $u=\ln R$ and $`P_0=n\ln2`$. For the coefficient bound $R$ let $W$ be the maximum over remaining cosets of the least width $1+\deg F$ achieving the last condition in (1). One can equally prescribe one member of each coset at which $F$ must vanish. Put

~~~math
      V=\max_{\alpha}\frac{P_0-rdu}{H},\qquad
                 d=\deg\alpha,\qquad H=\ln M(\alpha),
~~~

where $\alpha$ ranges over nontorsion algebraic units with $`rdu\lt P_0`$, and $M$ denotes Mahler measure. Then, uniformly in the discards and the optional prescription,

~~~math
         \boxed{\displaystyle
              W=V+o(n),\qquad
              V\le(4\ln2/9+o(1))\,n
                         \left(\frac{\ln f}{\ln\ln f}\right)^3 .}     \tag{3}
~~~

Indeed the golden ratio gives $V>n$ eventually, so we may restrict to $H\lt\ln2$. The degree is at most $(\ln2)f$ and coefficients are bounded by $2^{d+1}$, giving a finite maximum. For all degrees $d=O(f)$ the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) gives

~~~math
              H\ge(9/4-o(1))\rho,\qquad
                         \rho=\left(\frac{\ln\ln f}{\ln f}\right)^3
~~~

by eventual monotonicity and finiteness at bounded degree and measure. This proves the bound for $V$. In particular $\sqrt n\ln n/\rho=o(n)$ throughout our range.

## A small block count forces a short factor

Suppose $n\le mr$, $m\le n$ and $`\ln|A_{m,R}(b)|\le B_0`$ with $`B_0=O(n/r)`$. We claim there is a primitive irreducible polynomial $Q$ vanishing at $b$ with degree $d=O(f)$ and log measure $H>0$ such that

~~~math
                   mH+d(u-H)\le B_0+O(d\ln n),\qquad H\le0.27u .    \tag{4}
~~~

Here are the parameters for the [short factor and fiber argument](a-degree-cutoff-from-one-missing-short-sum.md#from-spacing-to-a-short-factor). Take $q=\lfloor R^{1/4}\rfloor$ and $`l=1+\lfloor B_0/\ln(q+1)\rfloor=O(f)`$. Since $l\le m$, two words of length $l$ with digits at most $q$ agree at $b$. A primitive irreducible factor $Q$ of their nonzero difference vanishes there, since the content is less than $p$. It cannot be the variable, and a cyclotomic factor of order $a$ would have $a\ge n$ and degree at least $\sqrt{a/2}$, impossible. Thus $H>0$, while $H\le\ln(lq)\le0.27u$ and $`\|Q\|_1\le2^d e^H\le R^{1/2}`$ eventually.

Set $v=\min(m,\lfloor(\ln p)/(4H)\rfloor)$. Then $v>d$ and $vH+d\ln(vR)\lt\ln p$, since $d=O(\ln n)$. The [projected fiber bound (6)](a-degree-cutoff-from-one-missing-short-sum.md#counting-a-fiber-by-projecting-a-parallelotope) gives $`vH+d(u-H)\le B_0+O(d\ln n)`$. If $v\lt m$, its first term alone is at least $(\ln p)/4-H$, contradicting $`B_0=o(n)`$. This proves (4).

When $`B_0=(\ln p)/r`$, (4) implies $`mH\lt B_0`$, so $H\lt\ln 2$ and $Q$ is the polynomial of a unit. We have $`m r H+rdu\le P_0+O(rd\ln n)`$. If $`rdu\ge P_0`$, this would imply $nH=O(\sqrt n\ln n)$, impossible by the bound in terms of $\rho$. Thus

~~~math
                           mr\le V+O(\sqrt n\ln n/\rho).
~~~

Take the first multiple $mr$ exceeding this upper bound with a sufficiently large implied constant. It still has $m\le n$ by the bound for $V$. Now (2) with $k=1,s=r$ proves $W\le V+o(n)$.

More generally, for any fixed $k,\epsilon$ and $\delta>0$, the stronger separation with $k$ prescribed roots and fewer than $\epsilon r$ total zeros holds unconditionally with digits bounded by $R$ at width

~~~math
                 mr,\qquad
                 m=\left\lceil
                    \left(\frac{4k\ln2}{9\epsilon}+\delta\right)
                                  \frac{n}{r\rho}\right\rceil .
~~~

Otherwise (2) gives (4) with $`B_0=(k\ln p+\ln\binom rs)/s`$ and $s=\lceil\epsilon r\rceil$. Thus $`H\le B_0/m=O(\rho)`$ eventually, making $Q$ a unit polynomial, and $H/\rho$ is bounded strictly below $9/4$, a contradiction.

## A coset whose partitions agree up to the bound

Choose a maximizing unit $\alpha$ for $V$ with minimal polynomial $Q$. Then $Q(Z^r)$ is irreducible. Otherwise $Z^r-\alpha$ is reducible over $K=\mathbb Q(\alpha)$ by the tower degree. The [relative norm argument](two-exceptions-in-a-coset-of-prime-order.md#forcing-an-irreducible-substitution) for prime $r$ gives $\lambda\in K$ with $\lambda^r=\alpha$. This unit has the same degree $d$ and log measure $H/r$, contradicting maximality.

Apply the [prime supply argument (7)](two-exceptions-in-a-coset-of-prime-order.md#finding-enough-primes-with-the-full-coset) to this unit. That argument uses only $dr=O(\sqrt n)$ and $H=O(1)$ for the discriminant, conductor and multiplicative order estimates. Both hold here. Hence even after the permitted discards there is an eligible coset with $b$ a reduction of $\alpha$.

Let $w=\lfloor V-4rd\ln n/H\rfloor=V-o(n)$. For any member $x$ of this coset, $Q(x^r)=0$ modulo $p$. If $F(x)=0$ with width at most $w$ and coefficients bounded by $R$, the resultant of $Q(Z^r)$ and $F$ is divisible by $p$. Its modulus is at most

~~~math
               (wR)^{rd} e^{wH}\le\exp(P_0-rd\ln n)\lt p ,
~~~

since $w\le n^2$ eventually and $Q(Z^r)$ has log measure $H$. Hence the resultant is zero and irreducibility gives $Q(Z^r)\mid F$. This forces vanishing on the entire coset and proves the lower bound in (3).

Under failure of uniform growth there are [nontorsion units of arbitrarily small positive log measure](one-short-nonzero-sum-of-forward-and-reverse-powers.md#why-the-reverse-powers-are-useful). For each fixed such unit $rdu/n\to0$, so $V/n\to\infty$ by taking their measures successively closer to one. The cosets just constructed then defeat (1) at every fixed linear width, even for the enlarged coefficients. This proves the converse of the test.
