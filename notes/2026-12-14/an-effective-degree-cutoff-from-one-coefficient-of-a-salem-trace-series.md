# An effective degree cutoff from one coefficient of a Salem trace series

Let $S$ be the minimal polynomial of a Salem number $\lambda>1$. Let $G=SC$ be monic, where $C$ is any product of cyclotomic polynomials, including the empty product. Put $d=\deg S$, $D=\deg G$, $F(z)=z^D G(1/z)$ and $g=\lceil D/4\rceil$. Define the single integer

~~~math
             A_D(G)=[z^{g-1}]\frac{D-2zF'(z)/F(z)}{(1-z)^2}.
~~~

The following cutoffs allow arbitrary middle coefficients. They bound the total degree, including every cyclotomic cofactor.

* If $A_D(G)\le Dg$, then $D<4096$ and $\log\lambda>1/256$. In particular this applies if the distance from the leading term to the next nonzero term of $G$ is at least $D/4$. It also allows dense polynomials with cancellation in the indicated signed coefficient.
* If $A_D(G)\le3Dg$, then $D<16384$.
* For every fixed $B>0$, even the larger budget $\log A_D(G)\le BD/(\log D)^3$ has a computable last possible degree. Every qualifying degree satisfies
  $`D\le\max\{20,\exp(\exp((20B)^{1/3}))\}`$.

For an arbitrary Salem polynomial the coefficient approximates the logarithmic measure with a degree-uniform error. At $g\ge2$,

~~~math
 (g-1)\log\lambda+\log2
 \ \le\ \log A_D(G)\ \le\ (g-1)\log\lambda+\log(Dg^2).
~~~

In particular a uniform Salem gap is equivalent to $A_d(S)\ge e^{cd}$ for some $c>0$ for all sufficiently large Salem degrees, taking $C=1$. The estimates below prove a superpolynomial lower bound at every sufficiently large degree. The positive constant in the linear exponent remains open.

## Computing and bounding the coefficient

If $s_j$ is the sum of the $`j`$th powers of the roots of $G$ with multiplicity, their generating function is $-zF'(z)/F(z)=\sum_{j\ge1}s_jz^j$. Thus

~~~math
 A_D(G)=Dg+2\sum_{j=1}^{g-1}(g-j)s_j .
~~~

The multiset of roots is closed under inversion, so $s_{-j}=s_j$. Each root $\alpha$ contributes $(\sum_{i=0}^{g-1}\alpha^i)(\sum_{i=0}^{g-1}\alpha^{-i})$. On the circle this is a squared absolute value. At both exterior and interior real roots it is at least $\lambda^{g-1}$. Each root contributes at most $g^2\lambda^{g-1}$ in magnitude. This proves the two bounds on the logarithm.

Writing $h=\log\lambda$, the two real roots $\lambda,\lambda^{-1}$ together contribute

~~~math
 2g+4\sum_{j=1}^{g-1}(g-j)\cosh(jh)
 \ \ge\ 2g^2+\frac{g^2(g^2-1)}{6}h^2 .
~~~

Here $\cosh t\ge1+t^2/2$ and $\sum_{j=1}^{g-1}(g-j)j^2=g^2(g^2-1)/12$. All other roots make nonnegative contributions. If $A_D(G)\le L Dg$, it follows for $D\ge64$ that

~~~math
 (Dh)^2\le\frac{6D^2(LD-2g)}{g(g^2-1)}
         \le\frac{384(L-1/2)}{1-16/D^2}\qquad(L\ge1).
~~~

For $L=1$ this gives $Dh<14$ and for $L=3$ it gives $Dh<32$. If the coefficient gap has the stated length then $F(z)=1+O(z^g)$, so each of $s_1,\ldots,s_{g-1}$ vanishes and $A_D(G)=Dg$. The signed coefficient criterion allows the entire weighted sum of these traces to be negative as well. [Earlier positive-matrix bound for an exactly vacant interval](../../research/lehmer-mahler-measure/the-degree-cost-of-cyclotomic-trace-cancellation.md#a-sharp-positive-matrix-obstruction-for-salem-polynomials)

## Excluding the tail

Write $f(y)=\log\log y/\log y$. Voutier gives $h>f(d)^3/4$ and also $h>2/(\log(3d))^3$. For $d<16$ the second bound gives $h>1/32$. For $16\le d\le D$ the first gives $h>f(D)^3/4$ since $f$ is decreasing there. Thus $h>f(D)^3/4$ for every $D\ge16$, since $f(D)\le1/e$. The function $D f(D)^3$ is increasing for $D\ge4096$: its logarithmic derivative with respect to $\log D$ is $`1-3/\log D+3/(\log D\,\log\log D)>0`$. At $D=4096$ we have $f(D)>1/4$ since $D^{1/4}=8<\log D$. At $D=16384$ we have $f(D)>1/5$ since $D^{1/5}<8<\log D$. These give $Dh>16$ throughout the first tail and $Dh>32$ throughout the second. Below the first cutoff the same two estimates give $h>1/256$. Thus the square-degree Gram determinant ratio for $S$ exceeds $1+1/128$ in the first class, by $\Delta_k(S)/\Delta_{k-1}(S)\ge M(S)^2$. [Voutier, main theorem and Corollary 2](https://arxiv.org/pdf/1211.3110#page=3) · [Gram determinant inequality](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

For $D\ge20$ we have $g-1\ge D/5$, so $\log A_D(G)>D f(D)^3/20$. Comparing this with $BD/(\log D)^3$ gives $(\log\log D)^3<20B$, as required. Conversely the displayed upper bound on $\log A_D$ shows exactly why a uniform linear exponent would give a uniform measure gap. For degrees outside all the fixed budgets just treated, the lower bound divided by $D$ can still tend to zero.

## A finite list and its scope

For any rational $T>1$ the degree generating function counting $G$ with $M(G)\le T$ and $A_D(G)\le Dg$ is a polynomial of degree at most 4095. Indeed $G$ is monic and its coefficient at distance $i$ from the leading term has magnitude at most $T\binom Di$ by the elementary symmetric functions. The resulting integer boxes can be enumerated, with factorization and real algebraic comparisons deciding membership. Deduplicating the factors $S$ gives the same degree cutoff for the underlying Salem polynomials. The positive lower margin already holds throughout the list. More generally any exponent budget above with an effective last degree gives a finite list at a fixed measure ceiling.

For example $X^6-X^4-X^3-X^2+1$ has $D=6$, $g=2$. Its trace polynomial $y^3-4y-1$ is irreducible by the rational root test and has roots in $(-2,-1),(-1,0),(2,3)$. In the totally real cubic field of a root $y$, $y^2-4$ is negative at a real embedding, so $X^2-yX+1$ is irreducible there. This proves that the sextic is Salem.

The leading-gap subclass cannot cover every Salem polynomial by choosing a cyclotomic multiplier. For example, take $Q(X)=X^3-X-1$ and $`Q^*(X)=X^3Q(1/X)`$. Salem's construction $`X^n Q(X)-Q^*(X)`$ gives distinct Salem numbers of unbounded degree approaching the real root of $Q$ from below. Their measures are eventually between $13/10$ and $4/3$. Once their degree reaches 4096 every choice of $C$ violates the quarter-gap condition and even $A_D(SC)>Dg$. This supplies actual examples beyond the cutoff hypothesis. It leaves open the possibility of a uniform exponential estimate on the remaining coefficients. [Smyth's account of Salem's construction, Section 3.1](https://www.maths.ed.ac.uk/~chris/papers/Salem_survey290115.pdf#page=6)

More generally a Salem factor with only cyclotomic cofactors cannot occur at arbitrarily large degree in $X^{2u}+X^u H(X)+1$ when $H$ is supported in $[-u/2,u/2]$, since the gap is at least $u/2=D/4$. A separate estimate for a narrower central block permits arbitrarily many exterior roots. [Arbitrary signatures with a growing middle block](mahler-measure-with-two-isolated-endpoints-and-a-growing-middle-block.md)
