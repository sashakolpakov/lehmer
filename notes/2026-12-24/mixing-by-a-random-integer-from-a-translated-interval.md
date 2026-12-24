# Mixing by a random integer from a translated interval

## The transition to uniform measure

Let $p$ be an $n$-bit prime and $x$ of multiplicative order at least $n$ modulo $p$. Put

~~~math
               A=\sum_{i=0}^{n-1}\{0,x^i\},\quad D=A-A,\quad S=\ln |A|.
~~~

Use the [retained near-minimizers of vanishing rate](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate), so $S\to\infty$ and $S=o(\ln p)$. Let $I$ be any arithmetic progression in $`\mathbb F_p`$ of at most $p$ terms with nonzero common difference. Write $`I^\times=I\setminus\{0\}`$ and $`M=|I^\times|\ge1`$.

Choose $Z$ uniformly in $`A\setminus\{0\}`$ and $q$ independently and uniformly in $I^\times$. For the law $\mu$ of $qZ$ we have

~~~math
           \boxed{\displaystyle
            p\sum_{u\in\mathbb F_p}\left(\mu(u)-\frac1p\right)^2
                            \le \frac pM\,e^{-S+o(S)}.}              \tag{1}
~~~

This is uniform in the position, length and step. In particular,

~~~math
      \ln |I A|=\min\{\ln p,\ln M+S\}+o(S),\qquad
      \frac{|I A|}p\ge\frac1{1+(p/M)e^{-S+o(S)}}.                   \tag{2}
~~~

Here $IA$ means products. For fixed $`0<\delta<1`$, if $`M\ge p\,e^{-(1-\delta)S}`$, the missing fraction is at most $e^{-\delta S+o(S)}$, and total variation distance to uniform is at most $\tfrac12 e^{-\delta S/2+o(S)}$. If $`M\le p\,e^{-(1+\delta)S}`$ then the support fraction is at most $e^{-\delta S}$ by counting the nonzero input pairs. These statements follow from (1) by Cauchy–Schwarz and $`|IA|\le\min(p,1+M(|A|-1))`$.

More generally, take any fixed $r\ge1$ and any random tuple $Y$ in $D^r$ with largest atom at most $e^{-rS+o(S)}$. Let $f=P/Q$ be a nonconstant rational function of $r$ variables over $`\mathbb F_p`$ of bounded degree, allowing its coefficients to vary. Use $Z=f(Y)$ conditioned on $P(Y)Q(Y)\ne0$. Then (1) still holds. In particular it applies to a translated signed sum, or to a ratio of two independent uniform ordinary sums with the zeros removed. For $r=1$ the support bound in (2) still has the matching upper bound to error $o(S)$ because $`|D|=e^{S+o(S)}`$ by the [alphabet count (2)](one-saturation-threshold-for-every-ideal-and-every-alphabet.md#counting-every-residue-including-the-largest-fiber) and complementation.

## A lattice estimate with a given leading coefficient

By scaling the output we may take the step to be one. Use an interval of consecutive integers of length $L$ lifting $I$, so $M\le L\le M+1$. For $z,z'\ne0$ write

~~~math
 \Lambda(z,z')=\{(u,v)\in\mathbb Z^2:u z=v z'\bmod p\},\qquad
 \lambda=\min_{0\ne w\in\Lambda(z,z')}|w|_2 .
~~~

The number $`C_I(z,z')`$ of pairs $u,v\in I^\times$ with $uz=vz'$ satisfies

~~~math
                C_I(z,z')\le M^2/p+O(1+M/\lambda).                  \tag{3}
~~~

Indeed $\Lambda$ has covolume $p$ and $\lambda^2\ll p$ by applying the pigeonhole principle to $i z-j z'$ with $0\le i,j\le\lceil\sqrt p\rceil$. A shortest vector is primitive in the lattice, so it extends to a basis. The lattice lies along parallel lines in its direction spaced by $p/\lambda$ with spacing $\lambda$ along each line. Take the square of side $L$ whose coordinate endpoints are half-integers around the lifted interval. The length of its chord on such a line, viewed as a function of transverse position and extended by zero, has integral $L^2$ and total variation $O(L)$ by concavity on its support. A Riemann sum of mesh $p/\lambda$ thus gives the sum of chord lengths as $L^2\lambda/p+O(L)$, since the oscillations over the mesh intervals sum to at most the variation. Counting points on each chord adds at most one to its length divided by $\lambda$. There are $O(1+L\lambda/p)$ lines meeting the square, so we obtain

~~~math
           L^2/p+O(L/\lambda+1+L\lambda/p)
                   = M^2/p+O(1+M/\lambda).
~~~

Excluding any zero residues can only lower the count.

## Averaging the discrepancy

We use the [exceptional input bound (2)](large-digit-boxes-from-a-fixed-number-of-signed-sums.md#counting-all-the-exceptional-inputs). In any fixed number $b$ of variables, the number of tuples in $D^b$ satisfying some equation

~~~math
          \sum_i c_i F_i=0,\qquad \prod_i\max(1,|c_i|)\le e^{O(S)}
~~~

is at most $e^{(b-1+o(1))S}$ for a fixed number of bounded-degree polynomials $`F_i`$ over $`\mathbb F_p`$, counting only combinations that are nonzero polynomials. Indeed $e^{O(S)}=p^{o(1)}$, so one can take the exponent in that bound arbitrarily small. Applying this to $P Q$ shows that the conditioning above discards mass at most $e^{-S+o(S)}$.

Take independent copies $Y,Y'$ with this conditioning and set $Z=f(Y),\ Z'=f(Y')$. Define

~~~math
            F_1=P(Y)Q(Y'),\qquad F_2=P(Y')Q(Y).
~~~

They are linearly independent as polynomials by nonconstancy. If $\lambda\le e^S$ then $`uF_1-vF_2=0`$ for a nonzero pair of integers with $`|u|,|v|\le e^S<p`$. The exceptional input bound with $b=2r$ and the atom bound give

~~~math
          \Pr(\lambda\le e^S)\le e^{-S+o(S)},\qquad
          \mathbb E(1/\lambda)\le e^{-S+o(S)}.                       \tag{4}
~~~

For $M\ge e^S$ equations (3) and (4) yield

~~~math
                  \mathbb E C_I(Z,Z')\le M^2/p+M e^{-S+o(S)}.       \tag{5}
~~~

For $`M<e^S`$, write the interval as $`a+\{1,\ldots,L\}`$. A contributing pair forces

~~~math
                  i F_1-j F_2+a(F_1-F_2)=0,\qquad 1\le i,j\le L.
~~~

The coefficient list on $`F_1,F_2,a(F_1-F_2)`$ is $(i,-j,1)$. This combination is nonzero as a polynomial since both $a+i$ and $a+j$ are nonzero modulo $p$. The exceptional input bound again costs probability at most $e^{-S+o(S)}$. There are at most $M$ contributing pairs for any two nonzero values, by uniqueness of the second multiplier given the first. This proves (5) in the remaining range.

Finally $`\sum_u\mu(u)^2=\mathbb E C_I(Z,Z')/M^2`$ by independence. Subtract $1/p$ and multiply by $p$ to get (1). The location of this transition depends on the observed $S$. A uniform lower bound on $S/n$ remains open.

## A uniform estimate without the minimizing hypothesis

For the original random variable $Z$ uniform on $`A\setminus\{0\}`$, (1) and (2) hold at **every** eligible input with

~~~math
                 S=o\left(n(\ln\ln n/\ln n)^{3/4}\right).
~~~

Indeed the only estimate needed about the two independent inputs is the exceptional count at product $e^{O(S)}$, and the [all-prime version (9)](large-digit-boxes-from-a-fixed-number-of-signed-sums.md#a-range-at-every-prime-without-minimizing) gives it for ordinary sums.

Consequently let $R=R(n)>0$ be any function with $R=o(n(\ln\ln n/\ln n)^{3/4})$. At **all** eligible inputs and for every progression as above,

~~~math
           \boxed{\displaystyle
            p\sum_u(\mu(u)-1/p)^2
                      \le \frac pM \exp(-(1-o(1))\min(S,R)).}       \tag{6}
~~~

For $S\le2R$ this follows from the preceding paragraph. For $S>2R$ the following elementary bound suffices even for arbitrary sets of size $e^S$ containing zero.

Given $Z$ fixed and nonzero, the probability over $Z'$ that $\lambda\le t$ is $O(t^2 e^{-S})$ for $`1\le t<p`$, by counting integer pairs and solving for $Z'$. Summing on dyadic scales up to $e^{S/2}$ and bounding the remaining tail directly gives $\mathbb E(1/\lambda)\ll e^{-S/2}$. For $M\ge e^{S/2}$ use (3) to get the right side of (6) with $O(e^{-S/2})$ in place of the exponential. For $`M<e^{S/2}`$ use $`\max_u\mu(u)\le1/(|A|-1)`$ to get the same bound.

## An equivalent lower bound for the number of collisions

Write $`B=A\setminus\{0\}`$ and $`N=|B|`$. For any arithmetic progression $I$ as above count ordered quadruples

~~~math
             E(I,B)=\#\{(i,j,y,z)\in(I^\times)^2\times B^2:iy=jz\}.
~~~

At retained near-minimizers of vanishing rate and at the inputs in the preceding small-growth range, (1) gives

~~~math
                    MN\le E(I,B)\le
                 \frac{M^2 N^2}p+M N^{1+o(1)} .                     \tag{7}
~~~

The lower bound just counts identical pairs. Both terms in the upper bound are needed to logarithmic precision, since Cauchy–Schwarz gives the other lower bound $M^2N^2/p$.

Uniform exponential growth is equivalent to the following finite assertion. There exists an absolute $`0<\epsilon<1`$ such that at all sufficiently large eligible inputs **some** arithmetic progression with $1\le M\le p^{1-\epsilon}$ satisfies

~~~math
                          E(I,B)\ge M N^{3/2}.                        \tag{8}
~~~

One can prescribe $`I=\{1,\ldots,\lfloor p^{1-\epsilon}\rfloor\}`$ instead. Indeed if $N\ge p^{3\epsilon}$ uniformly for small enough $\epsilon$, Cauchy–Schwarz proves (8) on that interval. Conversely a failure of uniform growth gives [arbitrarily late retained minima of vanishing rate](../2026-12-23/doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum). There $N\to\infty$ and $N=p^{o(1)}$, so (7) gives $E(I,B)\le MN^{1+o(1)}$ **simultaneously** for all allowed progressions. This rules out (8). The same argument works with $3/2$ replaced by any fixed exponent strictly between one and two, adjusting $\epsilon$. Proving that extra factor in the collision count remains open.
