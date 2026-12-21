# An exact Abel bound for scalar weighted subset sums

## Two sets in the same prime cycle

Take $N\ge2$, $n=N^3$, an $n$-bit prime $p$ and $`x\in\mathbb F_p^\times`$ with $`\sqrt p<\mathrm{ord}_p(x)\le(p-1)/2`$. Set $A=2^{\lfloor n/4\rfloor}$. Count **distinct residues**, using bits $`\epsilon_i\in\{0,1\}`$ independently in each definition. Put

~~~math
 \begin{aligned}
  s&=\ln\left|\left\{\sum_{i=0}^{N-1}\epsilon_i x^i\right\}\right|,
  \\ W_j&=\ln\left|\left\{\sum_{i=0}^{n-1}\epsilon_i(A+i)^{j-1}x^i\right\}\right|,
  \\ R_j&=\frac{N W_j}{n s},\qquad
  D_j=s-\frac{N W_j}{jn}=s(1-R_j/j).
 \end{aligned}                                                        \tag{1}
~~~

All the weights use the same shift. Each observation is a single scalar sum in the additive group of the field. There are no probabilities in (1).

By uniform growth we mean that the unweighted binary sums of length $m$ have cardinality at least $e^{cm}$ for some absolute $c>0$ at all sufficiently large $m$-bit primes and every multiplier of order at least $m$.

**Theorem.** Put $J=150$.

* At every finite input, $`R_j<j`$ for every $j\ge J$. If $s/N\le(\ln2)/j$, then $`D_j>1/2`$. Both bounds hold for **any** polynomial in $i$ over the prime field of degree less than $j$ in the long reading.
* Under uniform growth, $`R_j`$ is bounded absolutely, simultaneously over all orders and inputs. In particular for every sufficiently large fixed $j$ one has $`D_j\gg N`$ uniformly for large $N$.
* Under failure, for every fixed $K\ge J$ there is a constant $`C_K`$ such that at a positive proportion of the $N^3$-bit primes for **every sufficiently large $N$**, a single eligible $x$ satisfies

~~~math
             0\lt D_j\le C_K\ln N,\qquad
             0\lt j-R_j\le C_K(\ln N)/N
                         \qquad(J\le j\le K).                         \tag{2}
~~~

The same $x$ works for all integer shifts $2^{\lfloor n/4\rfloor}\le A\le 2^{\lfloor n/2\rfloor}$. The proportion can depend on $K$.

This locates the remaining inequality. It suffices to find **one fixed** $j\ge150$ and arbitrarily large $N$ for which $`D_j/\ln N`$ tends uniformly to infinity, even after discarding a vanishing fraction of the primes. The unconditional constant saving does not give that estimate.

There is also an integer comparison with freedom to choose the order and shift **after seeing the multiplier**. Write $S=e^s$, $`M_{j,A}=e^{W_j}`$ and $`b_N=\lceil\log_2\log_2 N\rceil`$. Uniform growth is equivalent to existence of a fixed $K\ge150$ such that, at arbitrarily large $N$, for every eligible pair $p,x$ one can find $150\le j\le K$ and an integer $2^{\lfloor n/4\rfloor}\le A\le2^{\lfloor n/2\rfloor}$ satisfying

~~~math
             \boxed{\displaystyle
                   M_{j,A}\, N^{b_N jN^2}\le S^{jN^2}.}
~~~

Indeed this asks for $`D_j\ge b_N\ln N`$. Under growth one sufficiently large order works for every shift. Under failure (2) defeats every allowed choice at the same multiplier since $`b_N\to\infty`$. Any prescribed integer sequence tending to infinity with $`b_N\ln N=o(N)`$ works here.

## Two Abel tests

At a single input put

~~~math
     F_{N,p,x}(z)=\sum_{j\ge J} R_j z^{j-J},\qquad
     L(z)=\sum_{j\ge J} j z^{j-J}
                =\frac{J-(J-1)z}{(1-z)^2}.
~~~

For $`0\le z<1`$ we always have $`F_{N,p,x}(z)<L(z)`$. Each individual series is a rational function with real coefficients, since the weights are periodic in $j$ with period $p-1$ for $j\ge2$, including a zero base. In particular each individual series has at most a simple pole at one.

Under failure the **exact** formula is

~~~math
       \boxed{\displaystyle
       \sup_{N,p,x} F_{N,p,x}(z)
       =\lim_{N\to\infty}\max_{p,x} F_{N,p,x}(z)
       =L(z)\qquad(0\le z<1).}                                     \tag{3}
~~~

Indeed (2) approximates every finite partial sum at one input, and the omitted tail of $L$ tends to zero at fixed $z$. Under growth the supremum is $O((1-z)^{-1})$. Hence growth forces strict inequality for the supremum at **each** $`0<z<1`$, since at some positive-weight order the coefficient has a uniform saving. Strict inequality at **one** $z\in[0,1)$ suffices for growth. The reverse implication at $z=0$ alone is not asserted. Equivalently, the series with coefficients $`\sup_{N,p,x}R_j`$ is exactly $L$ under failure and has bounded coefficients under growth. Under failure the equality in (3) also survives deletion of any $o(1)$ fraction of the primes at each length.

There is a second test in the length variable. Fix $j\ge J$ and average uniformly over all $N^3$-bit primes. Take an empty maximum as zero and put

~~~math
      a_{j,N}=\mathbb E_p\max_x e^{-D_j},\qquad
      G_j(z)=\sum_{N\ge2}a_{j,N}z^N .                               \tag{4}
~~~

The coefficients use only the cardinalities in (1), since writing $`M_j`$ for the long count and $S$ for the short count gives $`e^{-D_j}=M_j^{1/(jN^2)}/S`$. Under growth every sufficiently large fixed $j$ gives radius greater than one. Under failure **every** fixed $j\ge J$ gives radius one and some finite derivative diverges as $z\uparrow1$. Indeed $`1\ge a_{j,N}\gg_j N^{-C_j}`$ for every large $N$ by (2). For any integer $`r>C_j`$, the terms with $N$ between $(1-z)^{-1}$ and $2(1-z)^{-1}$ alone give $`G_j^{(r)}(z)\gg_{j,r}(1-z)^{C_j-r-1}`$ near one.

Thus even finiteness of all radial derivatives at one for one fixed order suffices. This test needs no analytic continuation theorem. Neither that smoothness assertion nor the strict inequality for the supremum in (3) is proved.

## Counting prefixes by volume with an endpoint gain

Let $\alpha$ be a nontorsion algebraic unit with minimal polynomial $P$, degree $d$ and $H=\ln M(P)>0$. Use the [triangular rounding theorem (2)](../2026-12-20/a-larger-determinant-range-for-triangular-rounding.md). For a real matrix $T$ of spectral radius less than one, a cyclic vector $b$ and $`|\det T|=e^{-h}`$ with $h\le1/50$, the binary attractor

~~~math
        C=\left\{\sum_{i\ge0}\epsilon_i T^i b\right\}
~~~

has positive Lebesgue volume. Indeed $e^{-1/50}>48/49$, and a translation and dilation pass from signs to bits. The length-$`m`$ cylinders $v+T^m C$ for distinct prefixes $v$ cover $C$. Their volumes are $`e^{-mh}|C|`$.

In fact the number $`S_m`$ of distinct prefixes satisfies

~~~math
                    \ln S_m\ge mh+\ln 2-h\qquad(m\ge1).              \tag{5}
~~~

Choose a representation of each prefix. Toggling the last bit gives a different prefix. The two cylinders have a common parent of volume $e^h$ times one cylinder. A uniform point of the chosen cylinder therefore belongs to its neighbor except with probability at most $e^h-1$. If $M(y)$ counts all cylinders containing the point, the mean of $1/M(y)$ on this cylinder is at most $1/2+(e^h-1)/2=e^h/2$. Integrating and summing over all cylinders counts $`|C|`$ exactly, proving (5).

For binary sums modulo $P^j$ over the integers take the real space of Taylor coefficients of orders $0,\ldots,j-1$ at the contracting conjugates $\beta$ of $\alpha$, imposing conjugate symmetry. Let $T$ act by multiplication by $\beta+u$ modulo $u^j$ in each coordinate ring, and take $b=1$. Hermite interpolation gives cyclicity. The log determinant loss is $jH$ by the unit product formula. Distinct prefixes in this space remain distinct modulo $P^j$. Thus if $jH\le1/50$ the log support at every length $m\ge1$ is at least $mjH+\ln2-jH$.

We also need the converse for a small ordinary count. If the length-$`N`$ binary sums at $\alpha$ have log cardinality at most $N(\ln 2)/150$, then $`H<1/50`$. Indeed group the contracting roots in real singletons and conjugate pairs, calling the sum of $`-\ln|\beta|`$ on a block its loss. If some block has loss at least $1/100$, one root has modulus at most $e^{-1/200}$. The powers on every 140th site starting at zero give distinct binary sums by geometric domination, since $`e^{-140/200}<1/2`$. Otherwise if $H\ge1/50$, take whole blocks until their loss first reaches $1/100$. Their loss is less than $1/50$, and (5) on just those coordinates gives log cardinality at least $N/100$. Both alternatives contradict the assumed count.

## The strict inequality at every finite input

If $s/N>(\ln2)/j$, then $`W_j\le n\ln2`$ suffices. Otherwise $N\ge j\ge150$ by the first bit. We use the following elementary lift, also valid whenever $N\ge150$ and $s/N\le(\ln 2)/150$.

There is a nonzero difference of two short words vanishing at $x$. After removing any initial power of the variable and choosing the sign, its ends are units. Choose a monic irreducible factor $P$ vanishing at $x$ modulo $p$. Its degree $d$ is below $N$ and $H=\ln M(P)\le\tfrac12\ln N$ by Jensen and Parseval. It cannot be cyclotomic, since a cyclotomic polynomial of degree at most $N$ has order at most $2N^2$ by $\varphi(r)^2\ge r/2$, whereas $x$ has order greater than $\sqrt p$. For a root $\alpha$ of $P$ and any short difference $f$, a nonzero norm of $f(\alpha)$ has logarithm at most

~~~math
                   d\ln N+NH<\ln p .
~~~

Thus $f(x)=0$ forces $f(\alpha)=0$ and conversely. In particular the two short supports have the same size. The preceding argument gives $`H<1/50`$ and

~~~math
          s\ge NH+\ln2-H,\qquad d\ln2\le s .                          \tag{6}
~~~

The last inequality uses the first $d$ powers, independent over the rationals.

We record the packing estimate used below. A family of algebraic integers in $\mathbb Z[\alpha]$ bounded in absolute value by $`L_\beta\ge1`$ at each conjugate $\beta$ has size at most $`\prod_\beta 8L_\beta`$. In each real coordinate, and each real and imaginary part for one representative of each complex pair, use half-open intervals of length $1/2$. Two different elements in one box would have difference of absolute norm less than one.

Write $`E=T\,d/dT`$ for the Euler operator. For a binary word $f$ of length $n$, its values $E^r f(\alpha)$ for $`0\le r<j`$ determine the long reading for **every** polynomial weight of degree less than $j$, by reducing $\alpha$ to $x$. The bound on each conjugate of each value is $`n^j\max(1,|\beta|)^n`$. Hence

~~~math
       W_j\le jnH+jd\ln(8n^j),\qquad
       D_j\ge\ln2-H-\frac{Nd}n\ln(8n^j).                            \tag{7}
~~~

Since $jd\le N$ by (6) and the smallness hypothesis, the last cost is at most $`(\ln8+3\ln N)/N<0.12`$ for $N\ge150$. This proves the asserted saving of $1/2$.

Under uniform growth, split the ordinary word of length $n$ into $N^2$ blocks of length $N$. Its support is at most $e^{N^2s}$. Thus $s\ge cN$ for large $N$, while $`W_j\le n\ln2`$. The bounded remaining values of $N$ have $s\ge\ln2$. This proves both conclusions under growth.

## Preserving all orders in one scalar sum

If uniform growth fails, the [ordinary estimate (1)](a-quadratic-bound-for-the-cost-of-binary-collisions-at-every-order.md#the-ordinary-cost-and-the-cost-of-higher-derivatives) supplies nontorsion algebraic units of arbitrarily small positive log measure. Indeed the ordinary negative log collision probability is at most the log support. Apply that estimate at the full bit length to a sequence of vanishing rates and take a nontorsion irreducible factor.

Fix $K\ge J$ and take one such unit $\alpha$ with minimal polynomial $P$, degree $d$ and $`0<H<1/(100K)`$. Keep it fixed as $N\to\infty$. At a positive proportion of the $n$-bit primes, $P$ has a root $x$ in the specified order interval by the [degree-one prime count](recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction) with a square root adjoined. Here $`2H<1`$. At every such root, packing the ordinary short sums gives

~~~math
                      s\le NH+d\ln(8N).                              \tag{8}
~~~

The short norm comparison and (5) also give $s\ge NH$ for large $N$.

For a difference $f$ of two binary polynomials of length $n$ define

~~~math
            Y_{j,A}(f)=\sum_{r=0}^{j-1}
                \binom{j-1}{r} A^{j-1-r} E^r f(\alpha).
~~~

The index weight is exactly $(A+i)^{j-1}$. For every $1\le j\le K$ and every shift in the stated interval,

~~~math
                  Y_{j,A}(f)=0\quad\Longleftrightarrow\quad P^j\mid f
                        \quad\text{over the integers}.               \tag{9}
~~~

Indeed each nonzero coefficient of this polynomial in $A$ has log absolute norm at most $`nH+dK\ln(2n)<d\ln A`$ for large $N$. If the evaluated sum vanishes, its constant coefficient belongs to $A\mathbb Z[\alpha]$, hence must vanish. Divide the equation by $A$ and repeat. This kills all the Euler coordinates. Their vanishing is equivalent to multiplicity at least $j$ by triangularity in the ordinary derivatives, $\alpha\ne0$ and separability. The reverse implication follows from the same identity.

For a fixed $j$ the number of different vectors of Euler coordinates on **ternary differences** is at most

~~~math
                     \exp(jnH+jd\ln(8n^j))
~~~

by the packing argument in (7). Each nonzero value in (9) has log absolute norm $`O_{P,K}(n)`$, by bounding the coefficients and $A\le2^{n/2}$. Thus it excludes only $`O_{P,K}(1)`$ primes of $n$ bits. Discard primes dividing such a nonzero norm for any coordinate vector, any $1\le j\le K$ and any of the allowed shifts. The total discarded is at most

~~~math
        \exp\big(n((\ln2)/2+KH)+O_{P,K}(\ln n)\big)=o(2^n/n).
~~~

On the remaining positive proportion, reduction to $x$ preserves (9) exactly, simultaneously for the whole list. Hence $`W_j`$ equals the integer log support modulo $P^j$, which is at least $njH$ by (5). Inserting (8) gives $`D_j\le d\ln(8N)`$ and $`j-R_j\le jd\ln(8N)/(NH)`$. This proves (2).

The shift matters. The [size of the shift](the-shift-size-needed-to-approach-the-abel-bound.md) separates a range where the normalized Abel sum tends uniformly to zero from one in which (3) still holds under failure.

## A quantitative gap at one half

Uniformly over the finite inputs at sufficiently large $N$, even with arbitrary polynomial weights of degree less than $j$ at each order, one has

~~~math
           \boxed{\displaystyle
                 302-F_{N,p,x}(1/2)
                   \gg \frac{\ln N\,\ln\ln N}{N}.}                    \tag{10}
~~~

The constant $302=L(1/2)$ is exact. A positive constant in place of the decaying lower bound in (10) for the prescribed shifts would prove uniform growth.

First we strengthen (6) for $t=s/N$ small. Use the cylinders in (5) with $m=N$, $h=H$ and all contracting conjugates. A single contracting embedding already distinguishes all the algebraic sums. Within each chosen prefix representation, varying its final $d$ bits produces $2^d$ distinct prefixes, by linear independence. Order these neighbors starting with the given prefix itself, so the first $2^r$ vary only the final $r$ bits. At a uniform point of the chosen cylinder, a neighbor among the first $2^r$ is missed with probability at most $e^{rH}-1$, by the common parent at depth $N-r$.

Write $`I_i`$ for membership of the point in neighbor $i$. Pointwise,

~~~math
                 \frac1{M(y)}
                 \le 1-\sum_{i=2}^{2^d}\frac{I_i}{i(i-1)} .
~~~

Indeed at most $M(y)-1$ of the indicated neighbors occur, and the weights are decreasing. Take the mean in this cylinder and sum the integrals as in (5). The weights for $`2^{r-1}<i\le2^r`$ sum to $2^{-r}$. Thus

~~~math
       e^{NH-s}\le 2^{-d}+\sum_{r=1}^d 2^{-r}(e^{rH}-1)
          \le 2^{-d}+\frac{2(e^H-1)}{2-e^H}\ll H.                   \tag{11}
~~~

Here is an elementary justification for absorbing $2^{-d}$. Take a prime $q$ between $4d^2$ and $8d^2$. The $q$-th powers of the conjugates are distinct, since otherwise a quotient has degree $q-1>d^2$. The resulting monic polynomial $`P_q`$ is irreducible and different from $P$ by its log measure $qH$. Modulo $q$ we have $`P_q=P`$ by Frobenius. Thus the nonzero resultant is divisible by $q^d$, by taking the norm of $`P_q(\alpha)`$ in $q\mathbb Z[\alpha]$. The absolute Vandermonde product on the combined list of roots is at least this resultant in absolute value, since each separate discriminant has absolute value at least one. Hadamard's inequality on its rows gives

~~~math
                   q^d\le (2d)^d \exp((2d-1)(q+1)H).
~~~

Consequently $H\gg d^{-2}$, which is enough for (11).

Put $a=(\ln 2)^2$. If $t\ge 2a/\ln N$, take $l=\max(J,\lceil(\ln2)/t\rceil+1)$. Then $`l-R_l\ge1`$ by the trivial bound on $`W_l`$. This term alone gives a deficit at least $2^{J-l}\gg e^{-a/t}\ge N^{-1/2}$. In the other range $`t<2a/\ln N`$, eventually $t\le(\ln2)/J$. Use (11) in (7) at order $J$, retaining $s-NH$ in place of $\ln2-H$. Since $H\le t$ we have

~~~math
      D_J\ge\ln(1/t)-O(1),\qquad
      J-R_J=\frac{J D_J}{Nt}\gg\frac{\ln N\,\ln\ln N}{N}.
~~~

All other differences are nonnegative. This proves (10).
