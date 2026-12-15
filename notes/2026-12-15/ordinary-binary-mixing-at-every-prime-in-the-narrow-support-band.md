# Ordinary binary mixing at every prime in the narrow support band

Let $p$ be prime, $x\in\mathbb F_p^\times$ have order greater than $\sqrt{8p}$, and $n=\lceil\log_2p\rceil$. Write $S_t$ for the ordinary binary subset sums of $1,x,\ldots,x^{t-1}$. Set $v=\lfloor\sqrt n\rfloor$, $Q=2^v$ and $E=10^{100}$. Assume

~~~math
          2^{(E-1)n}<|S_n|^{100E}\le |QS_{n+v}|^{100E}<2^{(E+1)n}.
                                                                        \tag{1}
~~~

From these finite data one can recover the marked integral unit polynomial $P$, its degree $d$ and its positive logarithmic Mahler measure $H$. Write $L=\ln p$ and $J=\lceil L/H\rceil$. Equivalently $J$ is the first integer with $M(P)^J\ge p$. This is close to one hundred times the initial binary width. [Finite recovery and estimates from the digit count](a-short-balanced-collision-from-the-large-digit-count-at-one-prime.md)

Let $\mu_t$ be the law of the sum at width $t$ with independent fair bits. For the ordinary affine transition $Tf(z)=(f(xz)+f(xz+1))/2$ on the prime cycle, let $`\|\cdot\|_{2,0}`$ denote the operator norm on mean-zero functions with the uniform measure. At **every** input satisfying (1),

~~~math
       \|T^J\|_{2,0}
            \le \exp\!\left[-\frac{\pi^2}{2}e^{-4L/J}\right]<0.009 .
                                                                        \tag{2}
~~~

Moreover, at $b=\lceil4\ln(4J)\rceil$ consecutive blocks of $J$ ordinary bits every residue has probability between $2/(3p)$ and $4/(3p)$. In particular $S_{bJ}=\mathbb F_p$ using only digits zero and one. The proof below gives the complete error bound for other numbers of blocks. Before $J-O(d\ln(2n))$ there is a nonconstant singular value arbitrarily close to one when the implied constant is chosen for the desired tolerance. The final section also counts how many singular values occupy shrinking intervals next to one. The single-block estimate concerns the largest nonconstant singular value of the actual affine walk. The larger width gives pointwise control starting from an individual residue.

## The half-width identifies the factor

The finite recovery theorem gives $n>10^{208}$, $d\le0.013\sqrt n$, $P(x)=0\pmod p$ and $H<0.0071$. The embedding box bound $|S_n|\le(6n)^d e^{nH}$ and (1) give $H>0.0068$, since $d\ln(6n)/n\le 0.013\ln(6n)/\sqrt n$. In particular $J<103n$. Put $t_0=\lfloor J/2\rfloor+1$.

For any nonzero polynomial $W$ of degree less than $t_0$ with integer coefficients, $W(x)=0\pmod p$ and Euclidean coefficient norm at most $6\sqrt J$, its only irreducible factor over $\mathbb Q$ vanishing at $x\pmod p$ is $P$, with primitive integral factors understood up to sign. To prove this, write $W=P^m U$ with $m\ge0$ and $P\nmid U$. By multiplicativity and Jensen's inequality, $`e^{mH}\le M(W)\le\|W\|_2`$. Thus $m\le150\ln(10J)$. If $\alpha$ is a complex root of $P$, the coefficient of $Z^m$ in $W(\alpha+Z)$ is the nonzero algebraic integer $P'(\alpha)^m U(\alpha)$. This also holds for $m=0$. The coefficient is $W^{[m]}(\alpha)$, for the Hasse derivative that takes $T^i$ to $\binom{i}{m}T^{i-m}$. Cauchy–Schwarz bounds its coefficient one-norm by $6J^{m+1}$. The product over embeddings gives

~~~math
       \ln |N(W^{[m]}(\alpha))|
          \le (t_0-1)H + d\ln(6J^{m+1}) < L.                           \tag{3}
~~~

Indeed $(t_0-1)H\le(L+H)/2$ and $200d\ln^2(10J)+1<L/3$ by the displayed bounds on $n,d,J$, since $\ln^2(1030n)/\sqrt n$ decreases in this range. If $U(x)=0$, evaluation modulo $p$ sends this nonzero derivative to zero, forcing its integral norm to be divisible by $p$. Thus $U(x)\ne0$ and $m\ge1$. This excludes competing marked factors even when $W$ has a repeated native factor.

The argument also gives a finite sufficient test independent of the band. For any marked monic irreducible unit polynomial of degree $d$ with $0<H<1/2$, put $m_0=\lfloor\ln(6\sqrt J)/H\rfloor$. If

~~~math
                 (t_0-1)H +d\ln(6J^{m_0+1}) < L,
~~~

the unique-factor conclusion for all these $W$ already follows. The dual determinant estimate below, the first inequality of (2), and (4) with its stated formula for $\kappa$ apply at this same prime. In particular they apply to every scalar reduction of a fixed such unit at all sufficiently large primes. This criterion also allows the degree and the measure to vary with the prime.

## Controlling all sublattices of the dual

Let $\Lambda_t$ be the index-$`p`$ sublattice of $\mathbb Z^t$ of coefficient vectors vanishing at $x$. We prove that each rank-$`a`$ sublattice of $`\Lambda_J^*`$ has Euclidean determinant at least $e^{-2a L/J}$. Fix $2L/J<w<1$. In the canonical Euclidean filtration by increasing slopes, take the rational space $V_t$ through the last slope at most $w$. Here the slopes are the increments of the lower convex hull of the smallest log determinant at each rank. Put $k_t=t-\dim V_t$. The low lattice $\Lambda_t\cap V_t$ has maximum slope at most $w$, and every rank-$`a`$ sublattice of the orthogonal quotient above it has determinant strictly greater than $e^{wa}$. All slopes of the integral lattice are nonnegative, so $k_t\le a_0=\lfloor L/w\rfloor<J/2$. Both coefficient paddings, inclusion and multiplication by $T$, carry $V_t$ into $V_{t+1}$. [Filtration, padding, and last equal pair](../../research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-determinant-at-the-last-equal-pair)

The low lattice at $t_0$ has positive rank $r$, since $t_0>a_0$, and determinant at most $e^{wr}$. Minkowski's convex body theorem in its span gives a nonzero $W$ of norm at most $2e^w\sqrt r<6\sqrt J$. For example a Euclidean ball of this radius contains a cube of volume greater than $2^r e^{wr}$ in an orthonormal basis of the span. The unique marked factor of this $W$ is $P$ by (3).

Suppose $k_J>0$. Full low rank at an earlier width would persist by the two paddings, so $k_t>0$ through $J$. From $t=a_0+1$ the codimensions are nonincreasing: any nonzero $V_t$ together with $TV_t$ spans at least one extra dimension. Among the last $J-a_0>a_0$ values there is an equal adjacent pair. At the last such pair $t,t+1$ let $k=k_t$. All later steps drop strictly and $k_J\ge1$, so $J-t\le k\le a_0$ and $t\ge t_0$.

At that pair the low space consists of the fitting multiples of a primitive integral polynomial $D$ of degree at most $k$. The equality $\dim(V_t+TV_t)=\dim V_t+1$ gives this description by induction on $\dim V_t$. The low lattice is saturated in $V_t\cap\mathbb Z^t$: otherwise its index there equals $p$ and its determinant is at least $p$, while its high quotient has determinant greater than one. Thus $D(x)=0\pmod p$. The padding inclusion puts the polynomial $W$ at width $t$ in $V_t$, so $D\mid W$. Its marked irreducible factor must therefore be $P$ and $\ln M(D)\ge H$.

The saturated lattice of the $t-k$ shifts of $D$ has determinant at least $M(D)^{t-k}$. This follows by reflecting the inner roots in the unit circle, using Parseval to retain the Gram matrix and taking the triangular minor on the first $t-k$ coefficient rows. The high quotient has determinant greater than $e^{wk}$. Their determinant product is $p$, giving

~~~math
              L>(J-2k)\ln M(D)+wk
                   \ge (J-2k)L/J+wk>L .
~~~

Hence $k_J=0$. Duality of the filtration then gives the determinant lower bound $e^{-wa}$ for every rank-$`a`$ sublattice of $`\Lambda_J^*`$. Let $w$ decrease to $2L/J$. In lattice terminology $`e^{2L/J}\Lambda_J^*`$ is weakly stable. The argument at this specific input controls the full dual filtration at the measured width. [Shift determinant and filtration duality](../../research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md)

## Ordinary Fourier multipliers and pointwise cover

For $h\in\mathbb F_p$ let $y_h$ be the vector with centered coordinates $hx^i/p\bmod1$ for $0\le i<J$. The vectors belong to $`\Lambda_J^*`$, and are distinct by their first coordinate. At $h\ne0$, the rank-one bound gives $`\|y_h\|_2\ge e^{-2L/J}`$. The fair binary multiplier has magnitude $`\prod_{i<J}|\cos(\pi (y_h)_i)|\le e^{-\pi^2\|y_h\|_2^2/2}`$ by integration of the tangent bound. The walk permutes the character basis by multiplication by $x^J$ with these weights. This proves (2).

For every positive integer $b$ the rotations of the blocks by $x^{jJ}$ permute the nonzero frequencies. Hölder's inequality and the Gaussian mass bound on a weakly stable lattice give

~~~math
 \begin{aligned}
 \max_z |p\mu_{bJ}(z)-1|
 &\le\sum_{h\ne0}|\widehat\mu_{bJ}(h)|
 \le\sum_{h\ne0}|\widehat\mu_J(h)|^b
 \\ &\le (1-e^{-\kappa b})^{-J}-1,
       \qquad \kappa=\frac{\pi}{4e}e^{-4L/J}>\frac14 .
 \end{aligned} \tag{4}
~~~

For the last step put $s^2=2e^{4L/J}/(\pi b)$. The vectors $e^{2L/J}y_h$ are among the nonzero points of the weakly stable lattice for $h\ne0$. Its Gaussian mass with weight $`e^{-\pi\|y\|^2/s^2}`$ is at most $(1-e^{-1/(2es^2)})^{-J}$, including the origin. For $b\ge4\ln(4J)$, Bernoulli's inequality gives $(1-e^{-\kappa b})^J\ge3/4$, proving the asserted pointwise bounds. [Letwin, Reis and Rothvoss, Corollary 4.4](https://arxiv.org/pdf/2610.29238#page=19)

The cube-covering theorem on the same dual lattice also gives every residue at the single width $J$ using digits from zero to $\lceil C\sqrt{\ln(2J)}\rceil$ with an absolute $C$. Apply it to $e^{-2L/J}\Lambda_J$ with the cube as unit ball and translate the resulting integral representatives into one nonnegative digit box. The estimate (4) instead uses fair binary digits throughout. A fixed-arity balanced collision on the density-one test and a uniform gap on the unrestricted determinant list remain open. [Letwin, Reis and Rothvoss, Theorem 1.2](https://arxiv.org/pdf/2610.29238#page=4)

## Before the critical width

For $d\le t$, set $D=|\mathop{\rm disc}P|^{1/d}$ and

~~~math
       \epsilon_t=\sqrt{dt/D}\,
             \exp\!\left(\frac{(t-1)H-L}{d}\right).
~~~

Whenever $\epsilon_t<1/2$, the mean-zero norm also satisfies

~~~math
                 \|T^t\|_{2,0}\ge 1-\frac{\pi^2}{2}\epsilon_t^2.          \tag{5}
~~~

Thus, for any fixed $0.009<c<1$, the first width with $`\|T^t\|_{2,0}\le c`$ lies between $J-O_c(d\ln(2n))$ and $J$. In the earlier part of this interval, retaining $D$ in $\epsilon_t$ gives the sharper input-specific bound. The lower endpoint follows from (5) with $D\ge1$, $H>0.0068$ and $J<103n$, by making $\epsilon_t$ small enough for (5) to exceed $c$.

Let $A$ be the $d\times t$ integer matrix whose columns are the first $t$ powers reduced to the power basis of $\mathcal O=\mathbb Z[\alpha]$. The first $d$ columns are the identity. The row space $V$ of $A$ is orthogonal to the coefficient shifts of $P$. Write $I$ for the kernel of $\mathcal O\to\mathbb F_p$ sending $\alpha$ to $x$. The lattice $`\Gamma=V\cap\Lambda_t^*`$ is $A^{\mathsf T}$ applied to the dual of $I$ in the power coordinates. Indeed the coefficient evaluation maps $\Lambda_t$ onto $I$, and $V$ is the row space of that evaluation in native coordinates. Hence $\Gamma$ contains $A^{\mathsf T}\mathbb Z^d$ with index $p$. Its covolume in $V$ satisfies

~~~math
 \det\Gamma=\frac{\sqrt{\det(AA^{\mathsf T})}}p
        \le\frac{t^{d/2}e^{(t-1)H}}{p\sqrt{|\mathop{\rm disc}P|}}.
~~~

Multiplying $A$ by the matrix of the first $d$ powers at all conjugates gives the matrix of all $t$ powers there. Hadamard's inequality for its Gram determinant yields the bound, since the original Vandermonde has squared determinant modulus $|\mathop{\rm disc}P|$. In particular $\sqrt d(\det\Gamma)^{1/d}\le\epsilon_t$. Minkowski's theorem bounds the length of a shortest nonzero lattice vector by this quantity, using a cube in an orthonormal basis to lower bound the ball volume. If it is less than $1/2$, the vector is already centered and is the phase vector of a nonconstant character. The product of its cosines is at least $1-\pi^2\epsilon_t^2/2$, proving (5).

## Counting almost invariant characters

Write $N_t(R)$ for the number of frequencies, including zero, with centered phase vector of Euclidean norm at most $R$ at width $t$. For $0<R<1/2$,

~~~math
 N_t(R)\ge (R/\epsilon_t)^d .
~~~

A translate of the ball of radius $R/2$ in $V$ contains at least its volume divided by $\det\Gamma$ lattice points, by averaging the translate over a fundamental cell. Subtract any one point from the others, also keeping the zero difference. The resulting distinct lattice vectors have norm at most $R$. They represent different characters since their pairwise differences have norm less than one and any nonzero integer vector has norm at least one. The ball contains a cube with side $R/\sqrt d$, proving the inequality.

When $`R\|P\|_2<1`$, every phase vector counted by $N_t(R)$ belongs to $V$. Its inner product with every coefficient shift of $P$ is an integer of absolute value less than one, hence zero. The problem is then exactly a ball count in $\Gamma$. A lower bound for its shortest vector gives the corresponding upper estimate

~~~math
 N_t(R)\le (1+2R/\omega_t)^d,\qquad
 \omega_t=\frac{\exp(((t-d)H-L)/d)}{\sqrt d\,\|P\|_1}.                  \tag{6}
~~~

To prove it, any nonzero $y\in\Gamma$ has coordinates $y_i=\mathop{\rm Tr}(\gamma\alpha^i)$ with $\mathop{\rm Tr}(\gamma I)\subseteq\mathbb Z$. This uses the nondegenerate rational field trace pairing on the rational power coordinates. Because $I$ is an ideal, $\gamma I$ lies in the trace dual of $\mathcal O$, which is $P'(\alpha)^{-1}\mathcal O$. Indeed for any polynomial $f$ of degree below $d$, Lagrange interpolation gives $\mathop{\rm Tr}(f(\alpha)/P'(\alpha))=[T^{d-1}]f$. Pairing the resulting lattice with the powers $1,\alpha,\ldots,\alpha^{d-1}$ gives an integral matrix triangular after reversing columns, with all diagonal entries one. Thus $P'(\alpha)\gamma I\subseteq\mathcal O$, and comparison of covolumes gives $|N(P'(\alpha)\gamma)|\ge1/p$.

At an embedding $\alpha\mapsto z$ put $P_z(T)=P(T)/(T-z)$. Its coefficients have modulus at most $`\|P\|_1`$ by synthetic division, starting from the leading end when $|z|\le1$ and the constant end when $|z|>1$. Taking the coefficient inner product of $P_z$ with the consecutive samples from $y_l$ through $y_{l+d-1}$ gives $P'(z)\gamma_z z^l$, where $\gamma_z$ is the same embedding of $\gamma$. Choose $l=t-d$ at exterior embeddings and $l=0$ at the others. Multiplication of the Cauchy–Schwarz bounds gives

~~~math
          p^{-1}e^{(t-d)H}
                   \le \big(\sqrt d\,\|P\|_1\,\|y\|_2\big)^d.
~~~

Thus $`\|y\|_2\ge\omega_t`$. Disjoint balls of radius $\omega_t/2$ about the lattice points in the radius-$`R`$ ball prove (6).

For an asymptotic statement fix $\theta\ge0$ and let $t/J\to\lambda$ with $0<\lambda<\infty$ along any sequence of band inputs with $p\to\infty$. Set

~~~math
 R=\frac{p^{-\theta/d}}{4t\|P\|_1},\qquad
 C_t=\#\{h\in\mathbb F_p:|\widehat\mu_t(h)|\ge e^{-\pi^2 R^2/2}\}.
~~~

Then the singular-value count satisfies

~~~math
        \frac{\ln C_t}{\ln p}\longrightarrow (1-\lambda-\theta)_+ .
                                                                        \tag{7}
~~~

If $\lambda+\theta>1$ then $C_t=1$ eventually. This counts modes of the ordinary affine transition within a shrinking distance of one and includes its constant mode. The cosine bound gives $C_t\le N_t(R)$. Conversely $C_t\ge N_t(R/2)$, since $-\ln\cos(\pi u)\le\pi^2u^2$ at $|u|\le1/4$. The logarithm of the ball-count lower bound is at least $`(1-\theta)L-(t-1)H-O(d\ln(2t)+d\ln\|P\|_1)`$, using $D\ge1$. Here $d\ln(2t)=o(L)$ and Mignotte's estimate for a bounded-measure irreducible polynomial gives $`\ln\|P\|_1=O(\sqrt d\ln(2d))`$, so $`d\ln\|P\|_1=o(L)`$ since $d=O(\sqrt n)$. In (6) the factor $`\|P\|_1`$ cancels against the choice of $R$. Taking logarithms gives the matching upper limit, since $d=o(L)$ and $tH/L\to\lambda$. When $\lambda+\theta>1$, $R/\omega_t$ tends to zero, and the ball contains only the origin. [Mignotte's estimate as stated by Amoroso and Mignotte, page 2](https://iris.unito.it/retrieve/d319db0a-3c6d-4f6d-ab8e-9ab54916190b/inequa.pdf#page=2)


As a finite check of the phase-ball statement, take $P=T^2-T-1$, $p=100019$, $x=3083$, $t=8$, and $R=1/8$. Direct enumeration gives $N_8(1/8)=235$ including zero. To reproduce it, enumerate $0\le h<p$, center the eight least residues of $hx^i$ in $[-50009,50009]$, and keep those for which 64 times the sum of their squares is at most $p^2$. All 235 selected vectors satisfy the ordinary integer recurrence $y_{i+2}=y_{i+1}+y_i$ in every position, as the condition $`R\|P\|_2<1`$ predicts.

## The leading term and an integer count for the degree-squared determinant

Let $v_d$ denote the Euclidean volume of the $d$-dimensional unit ball. The covering radius of $\Gamma$ in $V$ is at most

~~~math
                 b_t=\frac d2\epsilon_{t+d-1}.                            \tag{8}
~~~

Indeed take a nonzero Minkowski-short vector in the native dual lattice at width $t+d-1$. Its $d$ consecutive windows of length $t$ lie in $\Gamma$ and have norm at most $\epsilon_{t+d-1}$. If the original vector has trace parameter $\gamma$, the $d$ windows have parameters $\gamma,\alpha\gamma,\ldots,\alpha^{d-1}\gamma$. They are rationally independent by the power basis. Their vectors have rational entries and so are also linearly independent over the reals. The centered fundamental parallelepiped of their sublattice has radius at most the sum of half their lengths. This proves (8).

Suppose $0<b_t<R<1/2$ and $`R\|P\|_2<1`$. Write $\Delta_j$ for the Gram determinant of $P,TP,\ldots,T^{j-1}P$ with $\Delta_0=1$. Since $\det(AA^{\mathsf T})=\Delta_{t-d}$, volumes of Voronoi cells about the lattice points give the finite inequalities

~~~math
    (1-b_t/R)^d
       \le \frac{N_t(R)\sqrt{\Delta_{t-d}}}{p v_d R^d}
       \le (1+b_t/R)^d.                                                  \tag{9}
~~~

Indeed the union of the cells at radius at most $R$ contains the radius-$`R-b_t`$ ball and lies in the radius-$`R+b_t`$ ball. The Gram identity follows by complementary maximal minors of $A$ and the shift matrix, normalized by their identity and triangular minors. [Gram identity for the integral power basis](a-discriminant-bound-for-the-first-balanced-multiset-collision.md)

For the radii of (7) with $\lambda+\theta<1$, one has $d b_t/R\le\exp[-(1-\lambda-\theta+o(1))L/d]$. This follows from (8), $D\ge1$, and $`d\ln(t\|P\|_1)=o(L)`$. Hence (9) gives an asymptotic equivalent with relative error $O(d b_t/R)$. The singular-value count $C_t$ has this same leading term, with relative error $O(d b_t/R+dR^2)$. In fact $-\ln\cos(\pi u)=(\pi^2/2)u^2(1+O(R^2))$ uniformly for $|u|\le R$. The superlevel set lies between Euclidean balls of radii $R(1-CR^2)$ and $R$ for an absolute $C$, and $dR^2=o(1)$.

Here is one choice that needs only the input prime before counting. Put $R_0=2^{-\lceil n^{1/3}\rceil}$. The inequality $`2R_0\|P\|_2<1`$ follows uniformly for large $n$ from Mignotte's estimate and $d=O(\sqrt n)$. At every width $d\le t\le n+1$ we have $d b_t/R_0\le\exp(-c n/d)$ for an absolute $c>0$ and all sufficiently large $n$. Indeed $(t+d)H\le0.008n$ eventually, $L>(n-1)\ln2$, and $d\ln(1/R_0)+O(d\ln n)=o(n)$. This bound includes bounded $t$ when $d$ is fixed. Use the integer phase-ball counts, for which (9) has no cosine approximation error. They give

~~~math
 \begin{aligned}
 d&=\mathop{\rm round}\!\left(\log_2\frac{N_n(2R_0)}{N_n(R_0)}\right),
 \\ \frac{\Delta_{d^2}}{\Delta_{d^2-1}}
     &=\left(\frac{N_{d^2+d-1}(R_0)}{N_{d^2+d}(R_0)}\right)^2
                  (1+O(e^{-c n/d})).
 \end{aligned} \tag{10}
~~~

For the first formula the volume ratio is $2^d$ with relative error tending to zero. For the second apply (9) at the two displayed adjacent widths with the same radius. Both are at most $n+1$ by $d\le0.013\sqrt n$. Thus this use of the finite bounds does not require their width ratios to have positive limits. The counts use integer comparisons of the squared lengths of centered residue vectors after clearing $p$ and the dyadic denominators. For the corresponding singular-value superlevel counts the additional relative error is $O(dR_0^2)$.

When $d=o(n^{1/3})$, these counts and the explicit interval (9) even determine the exact rational Gram ratio by bounded-denominator reconstruction for all sufficiently large $n$. Its denominator in lowest terms is at most $\Delta_{d^2-1}$, which is at most $t^d e^{2(t-1)H}$ at $t=d^2+d-1$. The numerator has an analogous bound at $t+1$, so both are at most $\exp(O(d^2))$. In (8) one may bound $D$ below by one and $H$ above by $0.0071$ without reconstructing $P$. The resulting absolute interval width for (10) is $\exp[-c n/d+O(d^2)]$, smaller than the separation of two distinct candidate fractions with these denominator bounds. Bounds at individual inputs can instead be checked directly in (9). The ratios recovered in (10) belong to polynomials already satisfying (1); the unrestricted degree tail still requires a positive uniform margin.
