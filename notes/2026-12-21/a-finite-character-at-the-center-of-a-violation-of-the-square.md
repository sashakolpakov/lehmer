# A finite character at the center of a violation of the square

## Consequences for every frequency

Use the two collision experiments of [the exponential estimate](an-exponential-error-at-the-exact-quadratic-exponent.md#two-finite-collision-probabilities). Take $N\ge1$, $k$ a sufficiently large integer and $M=kN$. The two readings are modulo $T-x$ and $(T-x)^k$ over a prime field of bit length at least $N$ with $\mathrm{ord}(x)\ge N$, or modulo $P$ and $P^k$ over the integers for a monic unit polynomial $P$ with a nontorsion root. The negative log probabilities of agreement of two independent fair binary words at lengths $N,M$ respectively are $`u,w_k`$. Put

~~~math
                   t=u/N,\qquad \tau=t^{1-1/k}.
~~~

A frequency of the second reading gives a sequence of turns by evaluation at the powers of $T$. Work with centered representatives. At the prime these are precisely the centered turns of

~~~math
              \frac1p\sum_{h=0}^{k-1} v_h\binom ih x^{i-h},
                   \qquad v_0,\ldots,v_{k-1}\in\mathbb F_p ,
~~~

using any integral lifts inside the numerator. Over the integers the turns come from any additive character modulo $P^k$. For a list of $2M-1$ such turns $`y=(y_0,\ldots,y_{2M-2})`$ write

~~~math
           E(y)=\sum_i V(y_i),\qquad V(z)=-\ln\cos^2(\pi z)
~~~

with infinite value at a half turn.

**Theorem.** If $`w_k>k^2 u`$, then for absolute $c,c'>0$ every such frequency satisfies

~~~math
        \boxed{\displaystyle
            E(y)\le c/\tau\quad\Longrightarrow\quad
                     |y_{M-1}|\le e^{-c'/\tau}.}                    \tag{1}
~~~

The starting position of the list is arbitrary. In particular, over the integers every nonzero bilateral character of $P^k$ tending to zero at both ends satisfies

~~~math
                \prod_{i\in\mathbb Z}\cos^2(\pi y_i)
                                    \le e^{-c/\tau}.                 \tag{2}
~~~

For $k\ge\ln(1/t)$ the exponent $1/\tau$ is comparable to $1/t$. The finite test (1) applies also when $P$ has neutral roots. A single frequency violating (1) proves the exact sign $`w_k\le k^2 u`$ for its input. We do not establish existence of such a frequency in general.

The proof converts one frequency into a lower bound for the **actual** long collision probability. It uses the number of independent translated carry vectors and has no loss depending on a decay rate for the tails of the frequency.

## A packing bound for any monic recurrence

Let $R$ be a monic integer polynomial of degree $`1\le D<M`$ with unit constant term. Let $T$ be the lattice of its fitting coefficient shifts in width $M$, $`F_R(M)=\ln\det T`$, and $G$ the collision probability at length $M$ modulo $R$ over the integers. Suppose $y$ is any list of $2M-1$ centered turns with finite $E=E(y)$ for which all fitting rows of $R$ give integer values. Set

~~~math
  H=(y_{i+j})_{0\le i,j\lt M},\qquad
  J=\left(\sum_{l=0}^D R_l y_{i+j+l}\right)_{
                                      0\le i\lt M-D,\ 0\le j\lt M},
                 \qquad h=\mathrm{rank}_{\mathbb R} J .
~~~

Here $`R_l`$ is the coefficient of degree $l$. Then, for an absolute constant $C$,

~~~math
       \boxed{\displaystyle
       \ln G+F_R(M)\ge h e^{-C(1+E)}-C D(1+E).}                       \tag{3}
~~~

First take $h$ independent columns of $J$ and the corresponding translates of $y$ in $H$. Put

~~~math
      \mu=\min_i (1/2-|y_i|)>0,\qquad b=\mu/64.
~~~

We have $\ln(1/\mu)\le E/2+\ln\pi$ since $\sin(\pi\mu)\le\pi\mu$, and $`\sum_i y_i^2\le E`$ by the bound $V(z)\ge\pi^2z^2$ for centered $z$. Call entries of modulus greater than $b$ large. The whole list has at most $E/b^2$ large entries. Two translates can have large entries in a common row only when their displacement belongs to the difference set of the large positions. Greedy selection therefore leaves $s$ columns $`c_j`$, with disjoint sets of large rows, where

~~~math
                   s\ge h/(1+(E/b^2)^2)\ge h e^{-C(1+E)} .          \tag{4}
~~~

We can assume $h>0$. Let $`a_{ij}`$ equal $`(c_j)_i`$ at small entries and zero at large ones. Every row and column of $`(a_{ij})`$ has squared norm at most $E$, since each is drawn without repetition of indices from the same list.

## Keeping the small entries small

Choose independent Bernoulli variables $`X_j`$ of mean $\rho=e^{-K(1+E)}$, for a sufficiently large absolute $K$. Put

~~~math
       Y=\sum_j(X_j-\rho)c_j,\qquad
       W_i=\sum_j(X_j-\rho)a_{ij}.
~~~

Let $`L_i`$ be $`W_i/(16b)`$ rounded to the nearest integer, with a fixed rule at ties. The entropy of the integer vector $L$ satisfies

~~~math
                         \mathsf H(L)\le \rho s/100 .                \tag{5}
~~~

Here is a direct tail calculation. Put $`v_i=\rho\sum_j a_{ij}^2`$. For either sign and $z>0$,

~~~math
      \ln\mathbb E e^{\pm z W_i}
         \le (v_i/b^2)(e^{zb}-1-zb).
~~~

Indeed each centered summand is bounded by $b$ in absolute value, and in the exponential series its absolute moments of order $l\ge2$ are at most its variance times $b^{l-2}$. For $`v_i>0`$ use $`z=b^{-1}\ln(b^2/v_i)`$, positive by $`v_i\le\rho E`$ and large $K$. Since $`|L_i|\ge l\ge1`$ requires $`|W_i|\ge8bl`$,

~~~math
                     \Pr(|L_i|\ge l)\le 2e(v_i/b^2)^{8l}.
~~~

The entropy of $`L_i`$ is $`O((v_i/b^2)^4)`$, using $-p\ln p\ll\sqrt p$ for the nonzero masses and bounding the zero term by the probability of a nonzero value. The estimate holds trivially if $`v_i=0`$. By subadditivity, $`\sum_i v_i\le\rho s E`$ and $`\max_i v_i\le\rho E`$, the entropy of $L$ is $O(s(\rho E/b^2)^4)$, giving (5).

Suppose $\rho s\ge100$. With probability at least $1/2$ we have simultaneously

~~~math
      \rho s/2\le\sum_j X_j\le 2\rho s,
                 \qquad \|Y\|_2^2\le8\rho s E.                      \tag{6}
~~~

This follows from Chebyshev's inequality for the count and Markov's inequality since $`\mathbb E\|Y\|_2^2\le\rho s E`$. Conditional on (6) the maximum mass of a mask is at most $2\rho^{\rho s/2}$ and the entropy of $L$ is at most $2\mathsf H(L)$ by the chain rule. Thus for some fixed value of $L$ there are at least

~~~math
                          \exp((\rho s/3)\ln(1/\rho))
~~~

distinct masks satisfying (6). Indeed the log of the maximum size of such a class bounds the conditional entropy of the mask given $L$ under (6).

Fix one mask $`X^*`$ in this class and use all the vectors

~~~math
                       z=\sum_j(X_j-X_j^*)c_j .
~~~

Their carry vectors on the fitting shifts of $R$ are integral and pairwise distinct by independence of the selected columns of $J$. Moreover $`\|z\|_2^2\le32\rho s E`$. In every row the sum from the small entries has modulus at most $16b=\mu/4$ because the labels agree. The remaining contribution is at most one signed entry $`y_l`$, by disjointness of the large rows and the use of binary masks.

## Integrating near the different translates

Write $`D_0=(\mathrm{span}\,T)^\perp`$, of dimension $D$. For any $`w\in D_0`$ with $`\|w\|_\infty\le\mu/8`$ the vector $z+w$ is strictly inside the centered cube and

~~~math
                       E(z+w)\le C\rho s E+C\|w\|_2^2,               \tag{7}
~~~

using the same energy function on length $M$. Indeed in rows where the single signed entry is absent or has modulus at most $1/8$, the total has modulus at most $1/8+3\mu/8\le5/16$. There $V$ is bounded above by a constant times the square. Otherwise the distance to a half turn is at least $5/8$ of that for $`y_l`$, so the energy is at most $`V(y_l)+2\ln(8/5)`$ by concavity of sine. Every such $`V(y_l)`$ is bounded below by an absolute positive constant. Summing these costs over at most $4\rho s$ contributing columns proves (7).

By Fourier inversion, $G$ is the integral of the product of the cosine squares on the character torus of the reading. On each translate $`z+D_0`$ in the interior of the centered cube the measure is Euclidean volume divided by $\det T$, by [the slice normalization](a-gaussian-upper-bound-on-each-slice-of-the-collision-integral.md#the-cost-of-a-single-projection) with $\Lambda=T$. Different $z$ above give disjoint slices because of their carries. We have

~~~math
       \int_{D_0,\ \|w\|_\infty\le\mu/8}
                      e^{-C\|w\|_2^2}\,dw\ge e^{-C' D(1+E)}.
~~~

For clarity, restrict to the same box and decrease the integrand to $`e^{-C\|w\|_2^2/\mu^2}`$, then rescale by $\mu$. The resulting fixed Gaussian on $`D_0`$ has mass at least $e^{-O(D)}$ on the box of radius $1/8$. Indeed round each coordinate to a multiple of $1/8$. For a coordinate of variance $v$ bounded above by a fixed constant, Gaussian tails and $-p\ln p\ll\sqrt p$ give rounded entropy $O(v)$. These variances sum to $O(D)$. Two independent samples therefore match rounded labels with probability at least $e^{-O(D)}$, and their difference divided by $\sqrt2$ has the original law. The Jacobian $\mu^D$ costs $O(D(1+E))$ in the logarithm.

Combining the slices with (7) yields

~~~math
       \ln G+F_R(M)\ge
                  (\rho s/3)\ln(1/\rho)-C\rho sE-C'D(1+E).
~~~

Choose $K$ large enough to leave at least $\rho s$ before the dimension term. For $`\rho s<100`$ the single slice at zero suffices after increasing $C'$ since $D\ge1$. This argument includes $h=0$. Equation (4) proves (3).

## Retaining the degree saving for every order

Here we record the trial polynomial needed to apply (3). Suppose $`w_k>k^2 u`$. Identical words imply $`t<(\ln2)/k`$. With $L=\ln(1/t)$ there is a monic unit polynomial $R$ vanishing in the second reading, divisible over the integers by $P^k$ in the integer model, such that

~~~math
       1\le D=\deg R\le M e^{-c_1/\tau},\qquad
                   F_R(M)\le k^2 u+M e^{-c_1/\tau}.                  \tag{8}
~~~

The argument for $k\ge L$ is the signed comparison in [the exponential estimate](an-exponential-error-at-the-exact-quadratic-exponent.md#the-signed-comparison). We give the adjustment for all $k$, including $L>k$. The point is to reserve just enough of the logarithmic separation for rounding the multiplicities.

Use the [two terminal lattices](an-exponential-error-at-the-exact-quadratic-exponent.md#the-final-two-lattices) there with the lower threshold changed to

~~~math
               v=-\tfrac12\ln(1/\tau)+C_0
                       =-L/2+L/(2k)+C_0 .
~~~

Keep the upper threshold $3$, the fixed initial threshold $\lambda$ and the same greatest rank convention. Write $n$ for the last simultaneous tie width, $A,B$ for the two polynomials, $a,b$ for their degrees and $l=a-b$. We have $B\mid A$, $1\le b\le a\ll u$, $N-n\le3a$, $`F_A(n)+va\le48u`$, $`F_B(n)\ll u`$ and

~~~math
         F_A(n)-F_B(n)=(L/2-L/(2k)-C_0)l-E_0,
                          \qquad E_0\ge0.
~~~

Indeed $-L/2\le v\le-3L/8$ for large $k$, so the same determinant bounds, saturation and tie proof apply. The [change in volume bound (4)](an-exponential-error-at-the-exact-quadratic-exponent.md#the-volume-change-and-the-two-density-bounds) still holds with $t$, since $`F_A(n)\le48u+(L/2)a`$ and disjoint power bases at $\lfloor n/4\rfloor$ give at least $(L/2)a-O(u)$. Thus the coordinate projection bound remains $O(t)$ and the two density means and log measures are $O(t)$. In particular the mixed determinant argument still has separation $L-O(1)$.

Apply [the fixed point comparison (2)](a-fixed-point-for-the-weights-at-the-square.md#the-weighted-comparison) with parameter $\tau$. Its cost hypothesis holds from $`F_A(n)+va\le48u`$, the initial width is $O(Nt)$ and $t\le\tau$. The intermediate threshold $-L/4$ differs from $v$ by at least $L/8$, so the rank charged to $`E_0`$ in [the Gaussian sum estimate](a-varying-gaussian-weight-for-the-error-at-the-square.md#controlling-the-loss-between-the-two-thresholds) is at most $`8E_0/L`$ as before. Consequently, writing $\kappa=(\ln\pi)/2$,

~~~math
      u\ge F_B(N)+(\kappa-0.001)b-C_2 E_0/L
             -O(at+l e^{-c/\sqrt t}+N e^{-c/\tau}).
~~~

Take a large fixed $`D_1>C_2+1`$ and $`\theta=\lceil k D_1/L\rceil/k`$. Then $`D_1/L\le\theta\le D_1/L+1/k=o(1)`$. Use $R=A^{k\theta}B^{k(1-\theta)}$, of degree $D=k(b+\theta l)$. Both factors vanish in the ordinary reading. The same [mixed determinant calculation](an-exponential-error-at-the-exact-quadratic-exponent.md#the-signed-comparison) yields

~~~math
 \frac{F_R(M)+D\ln2}{k^2}
  \le F_B(N)+\left(\tfrac12+\frac{\ln2}k\right)b-\theta E_0
       +\theta l\left(-C_0+\frac{\theta L}{2}
                                  -\frac{L}{2k}+O(1)\right)+O(at).
~~~

The difference $\theta L/2-L/(2k)$ is at most $`D_1/2`$ even for $`k<L`$. Take $`C_0`$ large enough after $`D_1`$ so the parenthesis is at most $-1$. The constants in the separation estimate and $`C_2`$ are independent of $`C_0`$ for large $k$. Subtracting the preceding lower bound on $u$ and using $t+e^{-c/\sqrt t}=o(1/L)$ gives

~~~math
      \frac{F_R(M)+D\ln2}{k^2}
                       \le u-c_2 D/k+C N e^{-c_3/\tau}.               \tag{9}
~~~

By [the collision upper bound for a relation lattice](../2026-12-20/a-sharp-lattice-upper-bound-for-ordinary-binary-collision-entropy.md#any-list-in-an-abelian-group),
$`w_k\le-\ln G\le F_R(M)+D\ln2`$. Combining (9) with the violation proves (8), absorbing the factor $k$ in the volume error since $1/\tau\gg k$.

## The middle of the frequency window

Every frequency in the theorem gives integer carries for the trial $R$. More generally we can use any $2M-1$ turns with those integer carries. By (8) and $`G\le e^{-w_k}`$ we have

~~~math
                   \ln G+F_R(M)\le M e^{-c_1/\tau}.
~~~

For $E\le c/\tau$ with $c$ sufficiently small, (3) and (8) force $`h\le M e^{-c_4/\tau}`$ with an absolute $`c_4>0`$. The matrix of fitting rows of $R$ has rank $M-D$ by the end coefficient, and its product with $H$ is $J$. Thus $`\mathrm{rank}\,H\le D+h`$. Pair $H$ with the reversal permutation matrix. Its sum on the reverse diagonal is $`M y_{M-1}`$. By singular value decomposition and Cauchy–Schwarz,

~~~math
          M |y_{M-1}|\le \sum_j\sigma_j(H)
                      \le\sqrt{D+h}\,\|H\|_{\mathrm{Frob}}
                      \le\sqrt{(D+h)M E}.
~~~

This proves (1).

Finally suppose a nonzero bilateral character has total energy at most $c/\tau$. Then the integer output of $R$ on the centered turns has finite support by decay. It cannot vanish identically. Otherwise the square-summable list would be annihilated by $R$ as a real recurrence on the bilateral line, impossible by Fourier transformation since $R$ has only finitely many zeros on the circle. Position its first nonzero carry at index $M-D-1$ in the window. The first $M-D$ columns of $J$ are now triangular after reversal, with nonzero diagonal. Thus $h=M-D$, contradicting the rank bound. This proves (2).
