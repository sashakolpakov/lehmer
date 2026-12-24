# Reading the sparse injectivity widths from the prime cycle

Let $p>2^{N-1}$ be prime and let $x$ have order at least $N$ in its multiplicative group. Write

~~~math
         S=\ln\left|\sum_{i=0}^{N-1}\{0,x^i\}\right|,
            \qquad s=S/N,\qquad \ell=\ln(1/s).
~~~

We assume $s$ is sufficiently small. All constants are absolute. We give a finite test at $x$ for a list of widths. It uses integer lattices and rational linear algebra. At each width the test guarantees injectivity on every sufficiently small Hamming ball of binary words, including at primes where the full binary partition has no known lift.

## The test

Identify vectors of length $N$ with coefficient lists in increasing powers of $T$. Let $`\Lambda_x`$ be the lattice of integer vectors whose polynomial reads zero at $x$ modulo $p$. Choose the greatest-rank minimizer $M$ of

~~~math
        \ln\det M+(N-\mathop{\mathrm{rank}}M)\ln\sqrt2,
                            \qquad M\subseteq\Lambda_x ,
~~~

with determinant the covolume in the span. Take the inclusion-maximal rational subspaces $V\subseteq\mathbb Q^N$ satisfying

~~~math
        M\subseteq V,\qquad V\cap\mathbb Z^N\subseteq\Lambda_x,\qquad
                    \dim(V+TV)=\dim V+1 .                              \tag{1}
~~~

The last sum uses coefficient lists of length $N+1$. Record their codimensions in $\mathbb Q^N$, keeping ties and sorting in decreasing order,

~~~math
                        d_1\ge d_2\ge\cdots\ge d_m .
~~~

The list is nonempty. We verify finiteness and identify all its entries below.

## How many bits must change

**Theorem.** For each $1\le j\le m$ put $U=j/s$. For every real $t$ in the range

~~~math
              1\le t\le\frac{U^{1/4}}{(\ln U)^{3/4}},
                   \qquad w=1+\lfloor t d_j\rfloor ,
~~~

two distinct binary words on any $w$ consecutive powers of $x$ with equal endpoint must differ in at least

~~~math
                 \boxed{\displaystyle
                  c\,\frac{(U/t)^{5/3}}{\ln U}}                        \tag{2}
~~~

positions, for an absolute $c>0$. In particular the estimate at the **largest** degree $`d_1`$ through width $`1+d_1`$ is $c s^{-5/3}/\ell$.

There is a stronger way to use several entries together. Put $`D_j=\sum_{i=1}^j d_i`$. Through width $`D_m`$, every collision requires at least $\exp(c\ell/s^{4/3})$ changes. The next estimate applies even beyond $`D_m`$ when $m\le s^{-1/3}/\ell$. For every $1\le j\le m$ and every

~~~math
      1\le t\le \frac{s^{-1/4}}{(j\ell)^{3/4}},
                   \qquad w=1+\lfloor tD_j\rfloor ,
~~~

the number of changes in a collision is at least

~~~math
                 \boxed{\displaystyle c\,\frac{(st)^{-5/3}}{\ell}.}    \tag{3}
~~~

For instance, when $m$ is bounded, (3) gives a growing range past the sum of all the degrees. The factor $j$ in $U$ from (2) alone should be interpreted with care since $`d_j`$ can be much smaller than $`D_m`$.

For any integer $b\ge0$ with $2b$ strictly below the applicable distance bound, the endpoint identifies every input within $b$ bit flips of any prescribed word, given that word. For fair bits on the $w$ positions the largest endpoint probability is at most

~~~math
                      \left(\sum_{i=0}^{\min(b,w)}\binom wi\right)^{-1}.
~~~

Indeed the balls of radius $b$ about the words in one fiber are disjoint. The same probability bound holds if further independent bits are added.

## What the subspaces measure

Use the [common lift from two ordinary strides, (1)–(2)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients). The primitive gcd $G$ of the rows of $M$ is monic, reads zero at $x$, and satisfies

~~~math
                   f=\deg G\ll Ns/\ell,\qquad H_G=\ln M(G)\lt s ,
~~~

where $M(G)$ denotes Mahler measure. Each irreducible factor $P$ of $G$ reading zero at $x$ is called marked. It is the minimal polynomial of a nontorsion algebraic unit. In particular $M$ has positive rank and $`1\le f<N`$.

The maximal spaces in (1) are exactly the spaces of all multiples of a marked $P$ in width $N$. In particular $`d_1,\ldots,d_m`$ are the degrees of the distinct marked factors, with one entry for each factor regardless of multiplicity.

To prove this, let $r=\dim V$. The shift condition forces $V$ to be the span of the first $r$ shifts of one primitive integer polynomial $A$. This is immediate for $r=1$. For $r>1$ the space $`V'=\{v\in V:Tv\in V\}`$ has dimension $r-1$, and $V'+TV'\subseteq V$. The sum gains at least one dimension since shifting a polynomial of maximum degree increases the degree. Thus the sum equals $V$ and induction applies to $V'$. We have $\deg A\le N-r$, $A\mid G$ since $M\subseteq V$, and $A(x)=0\bmod p$ by (1). A marked factor $P$ of $A$ therefore exists. The space of all multiples of $P$ in width $N$ contains $V$ and satisfies (1), using Gauss's lemma for the integer vectors. These full spaces for distinct marked factors are incomparable since each contains its own generator. Their codimensions are their generator degrees.

For finiteness, comparison with the zero lattice bounds the covolume of a rank-$`r`$ minimizer by $2^{r/2}$. Its maximal minors in an integer basis are bounded by this number by Cauchy–Binet. They determine its rational span by Cramer's rule, and within that span a minimizer must be the entire intersection with $`\Lambda_x`$. Thus only finitely many spans need be checked. For (1) one may enumerate the first $r$ shifts of primitive polynomials of degree at most $N-r$ and coefficients of magnitude at most $2^{N+1}$, for $1\le r\le N$. This covers all candidates since $A\mid G$ gives $`M(A)\le M(G)<2`$ and the coefficient one-norm is at most $2^{\deg A}M(A)$ by the product over roots. The integer-vector condition can be tested on a basis of $V\cap\mathbb Z^N$.

## Proof of the distance bound

Among the first $j$ factors choose one $P$ with degree $d$ and log measure $H$ satisfying

~~~math
                d_j\le d\le 3f/j,\qquad 0\lt H\le 3s/j=3/U .
~~~

Indeed the degrees sum to at most $f$ and the log measures sum to at most $`H_G`$, so each upper bound excludes fewer than half of the $j$ factors. Fix a root $\alpha$ of $P$.

After a translation of the positions the difference of the two words gives a signed polynomial $F$ of degree $`n\le t d_j`$ with $F(x)=0\bmod p$. Let $k$ be the number of nonzero coefficients. We may suppose $k\le (U/t)^{5/3}/\ln U$, since otherwise (2) holds already with $c=1$. The coefficient two-norm is $\sqrt k$. We have

~~~math
       n\le 3tf/j\ll \frac{Nt}{U\ell}=o(N),
       \qquad d\ln k\ll \frac{Ns}{j\ell}\ln(j/s)\ll Ns .
~~~

The last bound uses $(\ell+\ln j)/j\le\ell$ for $\ell\ge1$. Thus $`ns+2d\ln\sqrt k<\ln p`$ for sufficiently small $s$. The common lift gives $P\mid F$. Only this sparse difference needs to lift.

Discard any initial zero coefficients and let $n'$ be the resulting degree. Then $d\le n'\le td$. With $R=n'/d$ and $Q=1/(RH)$ we obtain

~~~math
              Q\ge U/(3t),\qquad
              R-1\le t\le \frac{(U/t)^{1/3}}{\ln U}
                      \ll \frac{Q^{1/3}}{\ln Q}.
~~~

Here $U/(3t)$ tends uniformly to infinity and $y^{1/3}/\ln y$ is eventually increasing. The [block estimate (1)](a-stronger-distance-bound-for-binary-collisions-by-blocks.md#how-many-positions-have-to-change) now gives

~~~math
             k\gg Q^{5/3}/\ln Q\gg (U/t)^{5/3}/\ln U ,
~~~

as claimed.

## Combining the degrees

For a signed return of degree $`n<D_m\le f`$ and weight $`k<\exp(c\ell/s^{4/3})`$, the common lift gives divisibility by every marked factor. Indeed each degree is $\ll Ns^{4/3}/\ell$ by (1) of that lift, so $`ns+d_i\ln k<\ln p`$ for sufficiently small absolute $c$. This is impossible since the product of the distinct factors has degree $`D_m`$.

For (3) select among the first $j$ factors one satisfying

~~~math
               d\ge D_j/(3j),\qquad H/d\le 3s/D_j .
~~~

The factors violating the degree condition have total degree at most $`D_j/3`$. Those violating the height condition have total degree at most $`D_j/3`$ by the bound on the sum of the log measures. For $k\le (st)^{-5/3}/\ell$ and $`n\le tD_j\le tf=o(N)`$ we have $`ns+d\ln k\ll Ns<\ln p`$ for sufficiently small $s$, so again $P\mid F$. With the notation of the preceding proof,

~~~math
          Q=\frac{d}{n'H}\ge \frac1{3st},\qquad
          R-1\le 3jt\le \frac{3(st)^{-1/3}}{\ell}
                        \ll \frac{Q^{1/3}}{\ln Q}.
~~~

Applying the same block estimate proves (3). These bounds do not establish a fixed positive rate at the original width $N$.
