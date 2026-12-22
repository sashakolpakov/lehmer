# One complementary pair for simultaneous powers and derivatives

At an odd $n$-bit prime $p$ let $x$ have order above $p^{1/3}$. Use the [complementary count](balanced-signings-with-no-holes-and-with-prescribed-separated-holes.md#a-finite-test-using-the-constant-term-alone) $T$ of signings $`\sigma_i\in\{-1,1\}`$ on $`0\le i<n`$ satisfying $`\sum_i\sigma_i=\sum_i\sigma_i x^i=0`$. Put $t=n^{-1}\ln(2^n/T)$, with cost $+\infty$ for an empty family.

Let $`m=(m_0,m_1,\ldots)`$ be a finitely supported sequence of nonnegative integers with $`m_0,m_1\ge1`$. Count the **same signing** in every equation,

~~~math
       T_m=\#\left\{\sigma:
        \sum_{i=0}^{n-1}\sigma_i i^a x^{ki}=0
                  \quad (k\ge0,\ 0\le a\lt m_k)\right\}.
~~~

For $k=0$ take equality in the integers, and otherwise work modulo $p$. Use $i^0=1$. These equations match the power moments of the two complementary sets and test the polynomial of signs and its derivatives at the multipliers $x^k$. In characteristic zero the tests at a nonzero point are exactly vanishing to order $`m_k`$, by applying $`(X\,d/dX)^a`$. The same holds in characteristic greater than all the orders. Write

~~~math
                   D(m)=\sum_{k\ge1}k m_k,\qquad
                   t_m=\frac1n\ln(2^n/T_m).
~~~

## A finite test with a choice of equations

Fix any $`0<c<1/2`$ and any $L:(0,\infty)\to[1,\infty)$ bounded on every compact subinterval, for instance $L(t)=e^{1/t}$. If there is no absolute positive lower bound for the log number of ordinary binary subset sums per position over sufficiently large primes and multipliers of order at least $n$, then for **every** $\delta>0$ and **every sufficiently large** $j$, some input of bit length $n=j!$ has $`0<t<\delta`$ and satisfies

~~~math
     \boxed{\displaystyle
          \frac{D(m)t}{40}\le t_m\le 40D(m)t
          \quad\text{for all }m\text{ with }
          D(m)\le\frac1{2000t},\qquad 1\le m_0\le cj^2+L(t).}             \tag{1}
~~~

In particular every one of these tests has solutions. Choosing the input with $`t<1/2000`$, one can take all powers up to $\lfloor 1/\sqrt{2000t}\rfloor$ with simple zeros, or demand order $\lfloor1/(2000t)\rfloor$ at $x$ alone, and include all the ordinary moments up to $\lfloor cj^2+L(t)\rfloor-1$ in either test. For the first choice we used $K(K+1)/2\le K^2$ for $K\ge1$.

Thus it suffices to find some $\delta>0$ and infinitely many $j$ such that **at each input** with $n=j!$ and $`0<t<\delta`$ one can choose any one allowed $m$ with $`T_m=0`$. This is equivalent to growth, since under growth the [single complementary test](balanced-signings-with-no-holes-and-with-prescribed-separated-holes.md#a-finite-test-using-the-constant-term-alone) already bounds $t$ away from zero for all large inputs. The required exclusion remains open.

## Pointwise theorem before reduction

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ with no quotient of distinct conjugates a root of unity. Write $`P_k`$ for the monic minimal polynomial of $\alpha^k$, with $`P_0=X-1`$. Put

~~~math
       H=\ln M(\alpha),\qquad F=\prod_{k\ge0}P_k^{m_k},\qquad
                   W=H D(m)\le 1/1000 .
~~~

The distinct roots of $F$ stay distinct under raising to **any** common positive power. For different positive $k$ this follows by comparing absolute log heights $kH/d$, and within one $k$ it follows by hypothesis. Thus $\ln M(F)=W$. The signing equations at $\alpha$ are precisely divisibility of the sign polynomial by $F$. Denote this count by $`T_m(n,\alpha)`$.

Let $\tau$ be the order of $X$ modulo $(X-1)\bar F$ over $`\mathbb F_2`$, where the bar denotes reduction. This order exists since $F(0)=\pm1$. The count is zero unless $\tau\mid n$. For all sufficiently large multiples of $\tau$ we have

~~~math
  \boxed{\begin{aligned}
        T_m(n,\alpha)&\ge 2^{\,n-56 Wn-O_{\alpha,m}(1)},
        \\ 0.99 W&\le\frac1n\ln\frac{2^n}{T_m(n,\alpha)}\le39 W .
  \end{aligned}}                                                     \tag{2}
~~~

The starting length may depend on the whole list, including $`m_0`$. The multiplicity at $1$ costs nothing in the leading bounds.

For necessity reduce the sign polynomial modulo two. It becomes $(X^n-1)/(X-1)$, giving exactly the stated divisibility condition. For the lower bound on the cost, take coordinate columns of $X^i$ modulo $F$ in the power basis. Apply the [truncated Gaussian inequality (2)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list) for a binary atom, using the affine change between signs and bits. The successive charges are at least $W$. Indeed after the first $\deg F$ independent columns each charge is the log of an orthogonal length of the shifts of $F$ by the complementary volume identity, valid for any monic integer polynomial. Each such length is the coefficient norm of a monic real polynomial multiple of $F$, at least $e^W$ by Jensen and Parseval. By monotonicity the cost per site is at least $`\Phi_{\pi^2/2}(W)`$ in the notation of that inequality. In the [truncation error integral (3)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#how-much-the-truncation-costs) the lower endpoint is $s=(\pi^2/2)/(e^{2W}-1)>2/W$, so the error is at most $`5e^{-1/(2W)}<0.01W`$. The upper bound on the cost in (2) follows from its first line since $`56\ln2<39`$.

We prove the first line by adapting the [reserved progression construction](balanced-signings-with-no-holes-and-with-prescribed-separated-holes.md#reserving-a-small-fraction-of-the-positions) to the simultaneous equations. In particular we need a single finite set making **all** bounded corrections in the lattice of the product, including the derivatives. Corrections in each number field separately would leave the compatibility of these choices unresolved.

## The lattice and its expanding boxes

Use the real vector space $V$ with coordinates $(z,a)$ for roots $z$ of $F$ and $`0\le a<\mathop{\mathrm{mult}}_F(z)`$, respecting complex conjugation. Put

~~~math
              v_i=(i^a z^i)_{z,a}\qquad (i\in\mathbb Z),
              \qquad S v_i=v_{i+1}.
~~~

The operator $S$ on the block of $z$ has entries $z\binom ab$ for $0\le b\le a$ and zero otherwise. By polynomial evaluation with derivatives, $`G=\sum_i\mathbb Z v_i`$ is a full lattice isomorphic to $\mathbb Z[X]/(F)$, on which $S$ is invertible since $F(0)=\pm1$. Any progression $`v_{b+qi}`$ gives a finite-index sublattice of $G$. Indeed the distinct roots $z^q$ and unchanged multiplicities give the same dimension by evaluation with derivatives, using the invertible changes from $i^a$ to $(b+qi)^a$ and the factors $z^b$.

Split $`V=V_-\oplus V_0\oplus V_+`$ by modulus below, equal to and above one. On $[-A,B]$ with $A,B$ comparable and tending to infinity and $N=A+B+1$, the box of radius $c$ consists of $u$ satisfying

~~~math
         \|S_-^A u_-\|,\ \|S_+^{-B}u_+\|\le c,\qquad
                       |u_{z,a}|\le cN^{a+1}\quad (|z|=1).           \tag{3}
~~~

Use fixed coordinate norms. The powers defining the two end normalizations tend to zero as operators, including on nontrivial Jordan blocks.

**Approximation.** For any fixed $q\ge1$ with $qW\le1/50$ and any residue modulo $q$, signs on those sites of $[-A,B]$ approximate every point of (3) for some $c>0$ to bounded error in the **unnormalized** coordinates. The constants can depend on $F,q$ and the comparability bounds. There is a one-sided version on $[0,B]$ for the expanding and neutral coordinates alone.

We give the details first with stride one, allowing any system of these blocks with log measure at most $1/50$. Use the reciprocals $\lambda$ of the expanding roots and reciprocals $\mu$ of the neutral roots, repeated with multiplicities. For $r$ just below one form

~~~math
       \prod_\lambda \frac{1-Y/\lambda}{1-\bar\lambda Y}
            \prod_\mu\frac{1-Y/\mu}{1-rY/\mu}.
~~~

This has constant term one and boundary modulus at most $`e^{1/50}(2/(1+r))^{\#\{\mu\}}`$ counting repetitions. Since $`e^{1/25}-1<211/5000-1/128^2`$, Parseval permits a real polynomial $`A_0(Y)=1+\sum_{l=1}^M a_lY^l`$ with the same required zeros and multiplicities and $`\sum_{l\ge1}a_l^2<211/5000-1/128^2`$. Indeed truncate the Taylor series and correct its values and derivatives by an interpolating polynomial with zero constant term. The correction tends to zero by fixed-dimensional interpolation at distinct nonzero points, since all poles are outside the closed disk.

Apply the [triangular rounding inequality (1)](../2026-12-20/a-larger-determinant-range-for-triangular-rounding.md) in descending index order to real inputs $`|b_i|\le1/500`$. In the difference between the resulting signs and these inputs the columns are the coefficients of $`A_0`$ placed at $i,i-1,\ldots$, truncated at the lower end and each multiplied by a scalar bounded by $300$. For $i\ge M$ the column evaluates to zero at every expanding and neutral coordinate. This follows by expanding $(i-l)^a$ and using the zeros of $`A_0`$ at $1/z$ through derivative order $a$. The last $M$ columns at the lower end cost a bounded error.

To obtain inputs for the neutral targets set aside the last $`\dim V_+`$ sites of $[0,B]$. On the others the rows $`((i/B)^a z^i)_i`$ at neutral roots have Gram matrix divided by $B$ tending to a block diagonal matrix with blocks $`(1/(a+b+1))_{a,b}`$. Terms at distinct roots tend to zero by partial summation of a geometric series. Each block is positive definite by integrating squared polynomials. Thus the adjoint times the inverse Gram matrix solves the neutral equations with real inputs of size $O(c)$, since the scaled targets are $O(cB)$ and conjugate rows have conjugate targets. Their normalized expanding contribution is $O(c)$ by summability of $`\|S_+^{-i}\|`$. The reserved final columns, after normalization, form a fixed invertible matrix on the expanding coordinates by evaluation with derivatives. Use them to hit the expanding targets exactly with $O(c)$ inputs. This can change the neutral coordinates by $O(c B^a)$, which need not be bounded. To retain them exactly, first view this last correction as a linear map of the requested normalized targets. Scaling neutral outputs by $B^{-a-1}$, the combined map is the identity plus an operator of norm $O(1/B)$. Invert it before choosing the inputs. Taking $c$ sufficiently small now proves the one-sided assertion.

For the two-sided assertion use the reversed negative half with $S^{-1}$, requesting the contracting targets and zero neutral outputs there. The columns starting at $-1$ instead of $0$ differ by a fixed shift, with the same endpoint normalization up to fixed factors. Each half contributes bounded error at the opposite nonneutral end by summability. For stride $q$ use the blocks at $z^q$ with total log measure $qW$. On a residue $b$ the coordinates change by fixed triangular matrices from $(b+qi)^a z^b$. After neutral normalization these matrices and their inverses stay bounded because the interval length changes by a factor tending to $1/q$ and only lower powers enter each row. The two end normalizations differ by bounded powers of $S$ since the progression ends within $q$ of each endpoint. This proves the approximation.

## One finite set for all bounded corrections

Write $`G_{\rm odd}`$ for the group generated by all odd sites, with negative indices allowed. The set of finite binary sums of odd sites is **thick** in $`G_{\rm odd}`$, meaning that it contains a translate of every finite subset. We apply the [lemma about adding two sets of finite subset sums](../2026-12-20/thickness-and-full-density-for-hyperbolic-units.md#a-sum-of-two-sets-of-finite-subset-sums) to the lists of residues one and three modulo four. Their groups have finite index and sum to $`G_{\rm odd}`$. We check both hypotheses for each list.

First, the binary sums of a list have positive density along a Følner sequence. Use the approximation just proved with $q=4$, changing signs to bits. The centered binary readings approximate a box (3) to bounded error. All binary readings, including the midpoint translation, are in a constant enlargement of the box by summability at nonneutral places and the ordinary power sum bound at neutral ones. Covering the smaller box needs at least a fixed positive multiple of its volume in bounded neighborhoods. The lattice points of $`G_{\rm odd}`$ in the larger box number at most a constant times this volume and are a Følner sequence, since the norms of the linear normalizations in (3) tend to zero. Indeed thickening the box by a fixed bounded fundamental cell or translating by a fixed vector changes its volume by a vanishing relative fraction at the boundary.

Second, the finite binary sums are Bohr dense in their own group. Here is the argument including the higher derivatives. Write $`w_i=v_{b+4i}=U^i w_0`$, $U=S^4$, and let $\Gamma$ be the lattice generated by these sites. Call a character $\chi$ of $\Gamma$ decaying if $`\chi(w_i)\to1`$ in both directions. If a real functional $f$ modulo the dual lattice represents it, then $`(U^*)^i f\to0`$ modulo the dual lattice in both directions, by testing on finitely many generating sites. On the positive tail choose nearest dual lattice points $`b_i'`$. Eventually $`b_{i+1}'=U^* b_i'`$ by discreteness. Subtracting $`(U^*)^{-i}b_i'`$ gives a representative $`f_-`$ actually decaying under forward iteration, supported on $`V_-`$ alone. The negative tail gives $`f_+`$ supported on $`V_+`$ alone. A nonzero component on a neutral Jordan block cannot decay, since its iterates have polynomial coordinates times a unit-modulus phase. Thus $`f_--f_+`$ is integral on $\Gamma$ and vanishes on $`V_0`$.

If $\alpha$ has a neutral conjugate, every irreducible factor in the powered system has a neutral root, including the factor at one. Hence $`f_--f_+=0`$. Indeed a rational functional in a lattice basis that vanishes on the generalized eigenspace at one root vanishes at all its conjugate generalized eigenspaces, by applying field embeddings to algebraic bases of the kernels of powers of $U-z^4 I$. This covers every block. The supports of $`f_-,f_+`$ are disjoint, so the only decaying character is trivial.

If $\alpha$ has no neutral conjugate, the entire neutral part is the generalized eigenspace at one. Write $`V_h=V_-\oplus V_+`$, let $`\pi_h`$ be projection onto it, and put $`\mathcal T=V_h/\pi_h\Gamma`$. This is a torus since the splitting is rational by the relatively prime factors at one and off one. Every decaying character factors through

~~~math
       \phi:\Gamma\to\mathcal T,\qquad
                 u\longmapsto(u_-,0)=(0,-u_+)\pmod{\pi_h\Gamma}
~~~

using the torus character $`f_--f_+`$. The laws of the fair binary sums over $[-M,M]$ in progression indices, mapped by $\phi$, converge to a measure of full support on $\mathcal T$. Indeed the nonnegative and negative tails converge absolutely using the first and second representatives respectively. Their two binary attractors before projection have interior by the [self-affine rounding theorem (2)](../2026-12-20/a-larger-determinant-range-for-triangular-rounding.md), with contractions $`U_-`$ and $`U_+^{-1}`$ of absolute determinant $e^{-4W}>48/49$. The corresponding starting vectors are cyclic by the spanning of the list and projection onto each summand. This uses no diagonalizability. The support of the limiting law is the closed image of the two-sided bit space by continuity and full support of the fair product law. It has interior and is invariant in both directions under $U$ by shifting the sites. Every nonzero dual orbit on $\mathcal T$ is infinite, so $U$ is ergodic by Fourier expansion. This support is therefore the whole torus.

To finish either case, map $\Gamma$ by a finite tuple of characters into the compact closure $Y$ of its image. Take a weak limit of the fair binary laws along a subsequence. Its Fourier coefficients vanish outside the subgroup of $\widehat Y$ giving decaying characters on $\Gamma$, since the coefficients are products of $`(1+\chi(w_i))/2`$. The limit is invariant under the common kernel of that subgroup. The quotient by the kernel is represented by a finite list of the decaying characters, since $\widehat Y$ is a quotient of a finite-rank free abelian group. In the neutral case this quotient is trivial. In the other case its law has full support by the factorization through $\phi$ and the preceding paragraph. Invariance gives full support on $Y$ in both cases. This proves Bohr density and hence thickness by the lemma.

## Counting signings

Center the interval of $n$ sites at zero, writing it as $[-A,B]$ with $`|A-B|\le1`$. Translating by a fixed integer at any given width acts on $G$ by a power of $S$, so all the signing equations and the necessary condition $`\sum_i v_i\in2G`$ are preserved. The latter condition is precisely $\tau\mid n$ by the quotient description of $G$.

Choose the largest even $q\le1/(50W)$. We have $1/q\le56W$, since $1/(50W)\ge20$. Reserve the zero class modulo $q$. It consists entirely of even sites. The approximation statement at stride $q$ supplies constants $`c,C_0`$ for (3) and the absolute error of approximation.

Choose a finite set $E$ of even sites whose binary sums represent every class of $`G/G_{\rm odd}`$. Indeed the even sites generate the quotient, and the shift by two is invertible on it, so each generator repeats periodically and all integer coefficients can be realized by subsets. Given a signing with residual $u$ bounded by $`C_0`$, the half residual lies in $G$ by the congruence. Replacing the signs on $E$ can put this half residual into $`G_{\rm odd}`$, since the change is the difference of two binary sums on $E$. Its norm is now at most

~~~math
                      C_1=C_0/2+\sum_{i\in E}\|v_i\| .
~~~

By thickness, a fixed finite set of odd sites $J$ has a baseline choice of signs that can be changed by a total of $-2w$ for **each** $`w\in G_{\rm odd}`$ of norm at most $`C_1`$. Indeed this finite set of possible $w$ includes zero. Represent a common translate of its negative by binary sums, take $J$ to contain all the sites used, and change bits to signs. Both $E$ and $J$ are fixed before increasing the width.

Impose the baseline on $J$. At the upper end of every nonreserved progression modulo $q$, fix signs on the last $M$ sites so that their contribution after normalization by $`S_+^{-B}`$ is small. To do this, use the triangular rounding with zero inputs on these $M$ progression sites, in coordinates based at their first site. The expanding error there is bounded independently of $M$. Returning to the normalized original coordinates costs a power $`S_+^{-q(M-1)-b}`$ with $`0\le b<q`$, whose norm tends to zero. All earlier positions of that progression, with any signs, also give a vanishing bound as $M\to\infty$ by summability. Do the same in reverse at the lower ends for the contracting part. Take $M$ large enough that the combined nonneutral targets fall within (3). For large $n$ the fixed end pieces are disjoint from $E,J$ and each other.

Choose all remaining signs outside the reserved progression independently and fairly. At any neutral coordinate $(z,a)$ the random contribution has second moment $O(N^{2a+1})$ with $N=n$, while the fixed contribution is $O(N^a)$. By the second moment bound in finitely many coordinates, at least half of these choices for large $n$ leave targets for the reserved progression within (3). Approximate their negatives on the reserved progression and then correct exactly using $E$ and $J$. At most $`2^{|E|}`$ choices of the initially free signs can yield the same final signing, since no other initially free sign changes. The reserved progression uses $n/q+O(1)$ positions, and only a bounded number elsewhere were fixed. This gives $`2^{n-n/q-O_{\alpha,m}(1)}`$ signings and proves (2).

## Many ordinary moments at factorial lengths

Here we obtain a growing number of equations at one without any dependence on the starting lengths for higher derivatives in (2). We first prove a fact just about signs on the integers.

**Lemma.** Fix $`0<\rho<1`$. For all large $b$ put $B=b!$, $M=\lfloor\rho b\rfloor$ and $l=M(M+1)/2$. There are at least $2^B\exp(-O(l^2\ln B))$ signings $\eta$ with

~~~math
                 \sum_{i=0}^{B-1}\eta_i i^a=0
                               \qquad(0\le a\lt l).                      \tag{4}
~~~

Two different recurrences enter. For the parity of a rounded polynomial use

~~~math
           R(X)=\prod_{d=1}^M(1-X^d)^{M+1-d},\qquad
           K=\sum_s|[X^s]R|.
~~~

It vanishes to order $l$ at one. Over $`\mathbb F_2`$ it divides $1+\cdots+X^{B-1}$, where the sum includes every power starting at zero. Indeed every root has order dividing some $d\le M$, so occurs in $X^B-1$ with multiplicity $`2^{\nu_2(B)}`$, where $`\nu_2(B)`$ is the exponent of two in $B$. Even after removing one factor of $X-1$ this exceeds $\deg R=O(M^3)$ for large $b$.

We have

~~~math
                       \ln K\le \tfrac12 M\ln M+O(M).                \tag{5}
~~~

To see this put $r=1-1/M$. On the unit circle $`|1-z|\le r^{-1/2}|1-rz|`$. Also
$`\sum_{d=1}^M(M+1-d)\cos(dy)\ge-(M+1)/2`$ by expanding $`|1+\cdots+e^{iMy}|^2`$ with all the intermediate powers. Using the convergent log series,

~~~math
 \begin{aligned}
       \ln|R(e^{iy})|
       &\le -\tfrac l2\ln r-
         \sum_{h\ge1}\frac{r^h}h
                    \sum_{d=1}^M(M+1-d)\cos(dhy)
       \\ &\le -\tfrac l2\ln r +\tfrac{M+1}2\ln\frac1{1-r}.
 \end{aligned}
~~~

Each coefficient is bounded by the maximum modulus, proving (5).

Take any real polynomial $P$ of degree less than $l$. Write $`\|y\|`$ for distance to the nearest integer. If every $`\|P(i)\|<1/(2K)`$ on $[0,B)$, then

~~~math
                         \prod_{i\lt B}\cos(\pi P(i))\ge0.              \tag{6}
~~~

Indeed the rounded integers $`u_i`$ obey $`\sum_s [X^s]R\,u_{i+s}=0`$ on every fitting translate. This sum is integral and has magnitude at most $1/2$ by the exact recurrence for $P$. Taking the linear combination modulo two supplied by the divisibility above shows $`\sum_i u_i`$ even, giving (6).

A second recurrence spreads a single large distance. There is a polynomial $`A(X)=1+\sum_{h=1}^D a_h X^h`$ of degree $D\le l^3$ and coefficients in $`\{0,\pm1\}`$ vanishing to order at least $l$ at one. In fact the $2^{l^3}$ subsets of $[0,l^3)$ have at most $\exp(O(l^2\ln l))$ possible lists of the first $l$ integer moments. Subtract two with the same list and remove the initial monomial and a possible overall minus sign.

Fix any $i$ and choose the direction $\epsilon=\pm1$ allowing at least $(B-1)/2$ further sites. For $1\le d\le (B-1)/(2D)$ the recurrence for $h\mapsto P(i+\epsilon dh)$ gives

~~~math
                 \|P(i)\|^2\le D\sum_{h=1}^D
                                     \|P(i+\epsilon dh)\|^2 .
~~~

In the sum over $d$ each further site occurs at most $D$ times. Consequently if (6) fails then

~~~math
             \sum_{j\lt B}\|P(j)\|^2
                  \gg \frac B{D^3 K^2}
                  \ge \exp((1-\rho+o(1))b\ln b) .                   \tag{7}
~~~

The last inequality uses (5) and $\ln(b!)=b\ln b+O(b)$. The coefficients of $A$ have modulus at most one, so spreading the large distance incurs only a polynomial loss in $l$.

For independent uniform $`\theta_a`$ on $[-1,1]$ put $`P(i)=\sum_{a<l}\theta_a i^a`$. The average of the product in (6) is the probability of (4) by Fourier inversion. Its negative part has integral at most $\exp(-\exp((1-\rho+o(1))b\ln b))$ by (7) and $`|\cos(\pi y)|\le\exp(-\pi^2\|y\|^2/2)`$. On the other hand, on the box $`|\theta_a|\le1/(10l B^{a+1})`$ each $`|P(i)|\le1/(10B)`$, so the product is at least $1/2$. This box has probability $\exp(-O(l^2\ln B))$. Subtracting the negative part proves the lemma.

## Joining many blocks with matching moments

Here is a finite comparison for the same multiplier at any prime, or at an algebraic unit. Write $`T_m(n)`$ for the count at width $n$ and $m'$ for the profile replacing $`m_0`$ by one and keeping all the positive powers. Whenever (4) has a solution and $`1\le m_0\le l`$, for any block length $u\ge2$,

~~~math
         \boxed{\displaystyle
          T_m(Bu)\ge\left(\frac{T_{m'}(u)}
                        {\prod_{a=0}^{l-1}(2u^{a+1}+1)}\right)^B .}  \tag{8}
~~~

Indeed classify the signings on one block by their first $l$ ordinary moments. Keep a largest class, of size at least the quantity in parentheses. Choose one member independently on each block $i$ and multiply its signs by $`\eta_i`$. Each positive-power equation is preserved under translations by the binomial formula, since all the lower derivative orders at the same point are present. For the ordinary moments, the contribution at order $`a<l`$ of a block translated by $iu$ is $`\eta_i`$ times a polynomial in $i$ of degree at most $a$ common to every block. Thus (4) makes the total zero. At fixed $\eta$ the construction is injective.

## Passing to the finite test

If uniform growth fails, choose [strict degree records with arbitrarily small positive log measure](the-prime-power-images-of-a-degree-record.md#strict-records-and-ordinary-binary-sums). These have the required nontorsion quotients. Fix one with $`39H<\min(\delta,1/2000)`$ and $`H<1/1000`$. Use all profiles with $`m_0=1`$ and $D(m)\le1/(1000H)$, a finite family at this unit.

Choose $`\sqrt{2c}<\rho<1`$. For $n=j!$ put $b=j-\lfloor\sqrt j\rfloor$, $B=b!$ and $u=n/B$. Then $u$ grows faster than every power of $j$ and is divisible by every fixed positive integer for all sufficiently large $j$, as a product of a growing number of consecutive integers. Thus (2) applies at $u$ simultaneously for the finite family. For each of its members we may now increase $`m_0`$ to any integer up to $l$ of (4). By (8) the increase in cost per site over the bound $`56W\ln2+O_{\alpha,m'}(1/u)`$ is at most $O(l^2\ln u/u)=o(1)$. The lower cost bound $0.99W$ on the full width follows already from the equations with $`m_0=1`$. Consequently the cost at $n$ lies between $0.99W$ and $39W$ for all these choices, including the original profile. Here $W\ge H$ and the chosen $H$ is fixed and positive. We have $l\sim(\rho^2/2)j^2$, so eventually $l$ exceeds $cj^2$ plus the supremum of $L$ on $[0.99H,39H]$.

At every such sufficiently large width there is a [reducing prime of the required bit length and order](../2026-12-21/the-degree-and-measure-forced-by-one-large-sampling-probability.md#reductions-with-growing-degree). All the counts transfer exactly there. Indeed for $k\ge1$ with $`m_k>0`$ the absolute norm of a nonzero moment sum at $\alpha$ is at most

~~~math
                          n^{d(a+1)} e^{knH}\lt p
~~~

for all large $n$, since $kH\le W\le1/1000$ and the positive-power profiles are fixed as $n$ grows. A vanishing reduction therefore implies the original sum vanished. The ordinary moment equations are unchanged.

On this input $0.99H\le t\le39H$, so every profile in (1) belongs to the enlarged family just used. Dividing the two cost bounds by those for the original profile proves (1) since $`39/0.99<40`$. No uniform starting length as the field varies was needed.
