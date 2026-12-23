# The half logarithm with constant loss for every dimension

## An estimate uniform in the alphabet

Let $P$ be a monic integer polynomial of positive degree and constant coefficient $\pm1$. Write $`S_j`$ for the log number of remainders modulo $P$ of length-$`n`$ words with digits $0,\ldots,j$. Use the [binary count and lattice minimum](a-projected-center-at-the-logarithmic-penalty.md#the-estimate) with

~~~math
  S=S_1,\qquad s=S/n,\qquad \ell=\ln(1/s),\qquad u=\ln\sqrt2.
~~~

Thus $`\Lambda_n`$ is the integer lattice of multiples of $P$ in $n$ coefficient places. Let $`M_a`$ be the greatest-rank minimizer in

~~~math
  B_a(n)=\min_{M\subseteq\Lambda_n}
       \big\{\ln\det M+a(n-\mathrm{rank}\,M)\big\}.
~~~

Write $H$ for the log Mahler measure of the primitive gcd of the rows of $`M_u`$, and put $X=S-nH$ and $`Y=B_u(n)-nH`$. For small $s$ these parameters satisfy $0\lt Y\ll X$ and $Y\gg1$ by the [binary estimate (1)](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#a-bound-for-one-recurrence).

**Theorem.** For some absolute $C$, for all sufficiently small binary rates $s$ and simultaneously for every integer $j\ge1$,

~~~math
  \boxed{\displaystyle
       B_{\ln j+\ell/2-C}(n)\le S_j+O(s^{1/20}X).}                    \tag{1}
~~~

In particular $j=1$ removes the $\ln\ell$ loss on the additional dimensions in the [projected-center bound](a-projected-center-at-the-logarithmic-penalty.md#the-estimate). There is no dependence on $j$ in the error. The proof uses a covering of a section of a projected cube. The covering acts on exactly the directions of the lattice added at the higher threshold.

## Using only prefix centers

Use the parameters and projections of the [center construction (2)](a-projected-center-at-the-logarithmic-penalty.md#a-center-with-a-short-restricted-suffix), in particular

~~~math
  A=s^{-1/20},\quad m=\lceil Y/(sA)\rceil,\quad
  c_0=1/64,\quad k=n-\mathrm{rank}\, M_u .
~~~

Let $E$ be the orthogonal projection off $`M_u`$ in $k$ orthonormal coordinates, $`E_0`$ its first $n-m$ columns and $`J=E\Lambda_n`$. Put $`K_0=E_0[-c_0,c_0]^{n-m}`$. We first show

~~~math
 S_j\ge\ln\det M_u+\ln\mathop{\mathrm{vol}}(jK_0\bmod 2J)-k\ln2-O(Y/A).
                                                                         \tag{2}
~~~

At $j=1$ take zero suffix centers in the [integrated posterior (3)–(4)](a-projected-center-at-the-logarithmic-penalty.md#integrating-the-posterior-over-the-center). The same proof works for $j$ signs per prefix coordinate and a single sign per suffix coordinate. We detail the two changes.

First, the [triangular matrix rounding theorem](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#backward-rounding) allows positive integer multiplicities $`j_i`$ on its coordinates. For input $`|x_i|\le j_i/32`$, one can round to $`a_i`$ a sum of $`j_i`$ signs, with the same inverse error bound $50$. Indeed process $`e_i`$ precisely $`j_i`$ times in succession in the backward order. At every step the current energy matrix dominates the one in the single-step test for $`e_i`$, since every extra step adds $`(15/8)e_i e_i^{\mathsf T}`$. The inverse quadratic form can only decrease. Each use of the [one-step inclusion (5)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#one-rounding-step) reserves an interval $`[-1/32,1/32]e_i`$ and contributes one sign. The final error parallelepiped remains unchanged.

Apply this to the [prefix rounding matrix (8)](../2026-12-22/a-support-lower-bound-at-the-minimum.md#rounding-a-prescribed-center), with multiplicity $j$ on the prefix and one on the auxiliary coordinates. The prefix center bound is now $`c_0j`$, so the allowed perturbation $\kappa/4$ fits within $j/32$ for all sufficiently small $s$, where $\kappa=A^{-1/2}$. The auxiliary coordinates still give the same error bound $51\sqrt d$ in dimension $d$ of the early projection. The suffix distribution and the estimates of the Gaussian errors are unchanged. In particular the entropy and second moment estimates hold with precisely the errors of the cited construction, independently of $j$.

Second, the parity of each coordinate is fixed. After adding $j$ at the prefix and one at the suffix and dividing by two, the resulting words are allowed in the count $`S_j`$. Equality of remainders is preserved by this operation since the quotient is torsion free. Differences of words at equal sign remainder are still in $`2\Lambda_n`$, so the posterior integral uses the same lattice and the center domain $`jK_0\bmod 2J`$. This proves (2).

## Normalizing the shortened projection

For $n-m\le i\le n$ write $`C_i`$ for the first $i$ columns of $E$. We claim that each has full row rank, and the matrix

~~~math
    B_i=(C_i C_i^{\mathsf T})^{-1/2}C_i
~~~

has squared column norms at most $512s$. Start at $i=n$. At any step where full row rank holds, $`B_i`$ has orthonormal rows and annihilates every translate fitting in $i$ places of the minimizing lattice at width $\lfloor n/3\rfloor$ and threshold $256s$. This follows by nesting into $`M_u`$ before truncating the columns. That short lattice is nonzero since its cost is at most $48S$ and the zero lattice costs $256s\lfloor n/3\rfloor$. As in the [endpoint argument (5)](a-projected-center-at-the-logarithmic-penalty.md#leverage-and-the-free-directions), each of the $i$ coordinates is an endpoint of such a translate, giving the bound $1-e^{-512s}\le512s$. Here $m=o(n)$ since $Y\le48S$.

Deleting the last column multiplies the row Gram determinant by $`1-\|B_i e_i\|^2`$, by the matrix determinant lemma. This proves full rank inductively. In particular

~~~math
   D=(E_0E_0^{\mathsf T})^{1/2},\qquad B=D^{-1}E_0,\qquad
   0\prec D\preceq I,\qquad \ln\det D\ge-O(ms)=-O(Y/A).              \tag{3}
~~~

Put $`K=B[-c_0,c_0]^{n-m}`$ and $L=D^{-1}J$. Changing variables in the quotient volume of (2) gives

~~~math
   S_j\ge\ln\det M_u+\ln\mathop{\mathrm{vol}}(jK\bmod 2L)-k\ln2-O(Y/A).
                                                                         \tag{4}
~~~

Expansion by $D^{-1}$ cannot decrease any sublattice determinant.

## A covering at the square-root scale

We use [Letwin, Reis and Rothvoss, Lemma 4.3](https://hexagonmath.org/pdf/2612.01564v1#page=13). For every nonzero subspace $W\subseteq\mathbb R^k$ and full lattice $\Delta$ in $W$, let $\tau(\Delta^\vee)$ be the least determinant per dimension among nonzero sublattices of its dual, meaning the infimum of $`\det(\Xi)^{1/\mathrm{rank}\,\Xi}`$. We show

~~~math
    W=\Delta+\frac{C_0\sqrt{s}}{\tau(\Delta^\vee)}(K\cap W)          \tag{5}
~~~

for an absolute $`C_0`$. To verify the lemma's hypotheses take $`g\sim N(0,\rho^2 I_k)`$ with $`\rho=c_1/\sqrt s`$ for a sufficiently small absolute $`c_1>0`$. Let $f$ be a smooth odd function with values in $`[-c_0,c_0]`$, with $0\le f'\le1$ and $f'=1$ on $`[-c_0/2,c_0/2]`$. Define, applying $f$ coordinatewise,

~~~math
  Z=B f(B^{\mathsf T}g),\qquad
  T=B\mathop{\mathrm{diag}}(f'(B^{\mathsf T}g))B^{\mathsf T},
  \qquad R=g/\rho^2.
~~~

Then $Z\in K$ has mean zero, an interior point. For each smooth test function $h$ and vector $v$, Gaussian integration by parts gives

~~~math
     \mathbb E\langle Tv,\nabla h(Z)\rangle
                  =\mathbb E[h(Z)\langle v,R\rangle].
~~~

The variance of each entry of $B^{\mathsf T}g$ is at most $`512c_1^2`$ by (3) and the column bound. Thus $\mathbb ET\succeq I/2$ for small enough $`c_1`$, and $0\preceq T\preceq I$. In particular

~~~math
 \mathbb E\|(I-T)v\|^2\le
      \mathbb E\langle (I-T)v,v\rangle\le\tfrac12\|v\|^2,\qquad
 \mathbb E\langle v,R\rangle^2=\|v\|^2/\rho^2 .
~~~

The cited lemma with $r^3=1/2$ and $b=1/\rho$ gives (5). Its derivative test is on the whole space $\mathbb R^k$, so it applies also when the lattice spans a proper subspace.

## Separating the two sets of directions

Put $`v=\ln j+\ell/2-C_2`$, where $`C_2`$ is an absolute constant large enough that $`2C_0 e^{-C_2}\le1/2`$. Choose a greatest-rank minimizer $\Gamma\subseteq L$ of

~~~math
       \ln\det\Gamma+v(k-\mathrm{rank}\,\Gamma).
~~~

Let $`W=\mathop{\mathrm{span}}\Gamma`$, $r=k-\dim W$, and $L'$ be the projection of $L$ onto $W^\perp$. The optimizer is primitive, and $e^v\Gamma^\vee$ and $e^{-v}L'$ are weakly stable by [the quotient and sublattice tests](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#raising-the-last-threshold). In particular $\tau((2\Gamma)^\vee)\ge e^{-v}/2$ for nonzero $\Gamma$. By (5),

~~~math
           W=2\Gamma+((j/2)K\cap W).                                 \tag{6}
~~~

This holds trivially when $W=0$. Let $K'$ be the projection of $(j/2)K$ onto $W^\perp$. Each point there has a lift in $(j/2)K$. Adding the central section in (6) stays in $jK$ and fills its entire fiber modulo $2\Gamma$. By integration over a fundamental domain of $2L'$,

~~~math
 \mathop{\mathrm{vol}}(jK\bmod 2L)
        \ge 2^{k-r}\det\Gamma\,\mathop{\mathrm{vol}}(K'\bmod 2L').        \tag{7}
~~~

Indeed the kernel of projection on $2L$ is exactly $2\Gamma$, so changing the lift of any base point only translates a full fiber.

The remaining volume has the lower bound

~~~math
              \ln\mathop{\mathrm{vol}}(K'\bmod 2L')\ge(v-O(1))r.         \tag{8}
~~~

To see this for $r>0$, project $B$ to $W^\perp$ in orthonormal coordinates, obtaining a matrix $F$ with orthonormal rows and columns $`w_i`$ of norm at most $\sqrt{512s}$. Set $`\beta=c_0j/(2\sqrt{512s})`$. The zonotope

~~~math
         Z=F\prod_i[-\beta\|w_i\|,\beta\|w_i\|]
~~~

lies in $K'$ and in the ball of radius $\beta\sqrt r$ by contraction and $`\sum_i\|w_i\|^2=r`$. Its volume is at least $(2\beta)^r$, since the sum-of-segments formula gives

~~~math
   (2\beta)^r\sum_{|I|=r}|\det F_I|\prod_{i\in I}\|w_i\|
              \ge(2\beta)^r\sum_{|I|=r}(\det F_I)^2=(2\beta)^r.
~~~

Here $`F_I`$ uses the columns in $I$. Integrating $`\exp(-\|x\|^2/(2e^{2v}))`$ on $Z$ gives at least $(2\beta)^r\exp(-r\beta^2/(2e^{2v}))=\exp((v-O(1))r)$ since $\beta/e^v$ is an absolute constant. Periodization bounds this above by $`\mathop{\mathrm{vol}}(K'\bmod 2L')\Theta_{2L'}(e^v)`$ using maximality of the centered Gaussian sum. By weak stability of $e^{-v}L'$ the [Gaussian bound at scale one half](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) gives $`\ln\Theta_{2L'}(e^v)=O(r)`$. This proves (8), including the zero-dimensional case by convention.

Combining (4), (7) and (8) yields

~~~math
   S_j\ge\ln\det M_u+\ln\det\Gamma+(v-O(1))r-O(Y/A).
~~~

Lift $D\Gamma\subseteq J$ under $E$ to its inverse image in $`\Lambda_n`$. This trial lattice has codimension $r$ and determinant $`\det M_u\det(D\Gamma)\le\det M_u\det\Gamma`$ by (3). Here the kernel of $E$ on $`\Lambda_n`$ is $`M_u`$ by primitivity. Testing at $v$ minus a sufficiently large absolute constant and using $Y\ll X$ proves (1).

## Consequence for alphabet growth

Let $d=\deg P$ and let $`k_b=n-\mathrm{rank}\,M_b`$. With $a=\ell/2-C$ as in (1),

~~~math
  \boxed{\displaystyle
  \int_0^{\ln j} k_{a+t}\,dt
       \le S_j-S_1+(S_1-B_a(n))+O(s^{1/20}X).}                       \tag{9}
~~~

Indeed $`B_b(n)`$ is a minimum of finitely many affine functions after retaining a least determinant at each possible rank, so its derivative is $`k_b`$ almost everywhere. Subtract $`B_a(n)`$ in (1). Since $`k_{a+t}\ge d`$, the left side is at least $d\ln j$. More precisely, for $j>1$ it is at least $`k_{a+\ln j}\ln j`$. Thus a measured increase in alphabet size controls the dimensions still missing at that higher threshold, with the slack $`S_1-B_a(n)`$ charged only once. The estimate does not bound that slack by a power saving on $X$.
