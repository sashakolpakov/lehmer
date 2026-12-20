# Filling the embedding body with a neutral conjugate

Under the hypotheses below, ordinary binary sums fill a fraction at least $\exp(-o(d))$ of their embedding body along sequences of degree $d$ with log Mahler measures tending to zero. This allows the [archimedean bound on the critical coefficient](the-archimedean-bound-on-the-critical-coefficient.md) to apply to the original binary supports.

## The coefficient bound

Let $\beta$ be a nontorsion algebraic unit with a conjugate on the unit circle. Write $d$ for the degree, $H=\ln M(\beta)$ and $b$ for the number of unit-circle conjugates, counting both members of a complex pair. Suppose there is an integer $q\ge2$ with

~~~math
             \mathbb Q(\beta^q)=\mathbb Q(\beta),\qquad qH\le1/200.      \tag{1}
~~~

Let $A_n\subset\mathcal R=\mathbb Z[\beta]$ consist of all distinct binary sums of $1,\beta,\ldots,\beta^{n-1}$. Put $s_n=|A_n|$ and

~~~math
       Z_n=\sum_{z\in\mathbb Q(\beta)^\times}
           \left(\frac{\#\{(a,c,e,f)\in A_n^4:
                                   a-c=z(e-f)\ne0\}}{s_n^3}\right)^2 .
~~~

This is the [critical moment](the-critical-moment-of-ratios-of-binary-differences.md) at every reduction of $\beta$ to an $n$-bit prime for sufficiently large $n$. Indeed the products of the embedding radii below bound the norms of differences by $O_\beta(e^{nH}n^b)$ and the determinants of two pairs of differences by $O_\beta(e^{2nH}n^{2b})$, both below the prime.

**Theorem.** The binary sums satisfy hypothesis (1) of the [fixed-field estimate](the-archimedean-bound-on-the-critical-coefficient.md#the-coefficient-at-a-fixed-field) with a compact body of positive volume and

~~~math
                  \delta=\exp\left(-\frac{3b}{2(q-1)^{2/3}}\right).     \tag{2}
~~~

Consequently along every sequence of such units with $H\to0$ and no quotient of distinct conjugates a root of unity,

~~~math
        \boxed{\displaystyle
          \limsup_{H\to0}
             \left(\limsup_{n\to\infty}\frac{Z_n}{\ln s_n}\right)^{1/d}
                 \le\sqrt{32/(27e^{\gamma_{\rm E}})}<0.817 .}           \tag{3}
~~~

Indeed the degrees tend to infinity by finiteness at bounded measure and degree, which follows by bounding the coefficients. Take $q=\lfloor1/(200H)\rfloor$ for sufficiently small $H$. The quotient condition gives the degree equality in (1) for every power. Now $\ln(1/\delta)=o(d)$, so the [growing-degree estimate (8)](the-archimedean-bound-on-the-critical-coefficient.md#growing-degree) applies.

In fact (3) holds for **all** sequences of nontorsion units with a unit-circle conjugate and $H\to0$. The [last section](#when-a-power-identifies-conjugates) removes the condition on quotients.

We prove (2) with $\beta,q$ fixed. All starting widths and auxiliary constants may depend on them.

## The three factors of the body

Use the real embedding space with one plane for each complex conjugate pair. Write its three coordinate blocks as $V_+,V_-,V_0$ for the conjugates outside, inside and on the unit circle, respectively. In these coordinates write $\beta_+,\beta_-,\beta_0$ for the embedding vectors and define

~~~math
    T_n(z_+,z_-,z_0)
        =(\beta_+^{1-n}z_+,z_-,z_0/n),\qquad
    v_n=\frac{e^{(n-1)H}n^b}{\mathop{\mathrm{covol}}(\mathcal R)} .
~~~

Products and powers are coordinatewise. On $V_+$ let $T_+$ be multiplication by $\beta_+^{-1}$ and on $V_-$ let $T_-$ be multiplication by $\beta_-$. Use the vector of ones $\mathbf1$ in the appropriate space. The two endpoint sets are

~~~math
        E_\pm=\left\{\sum_{i\ge0}e_i T_\pm^i\mathbf1:
                                      e_i\in\{0,1\}\right\}.
~~~

They are compact with positive volume by the [binary self-affine theorem (1)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md) after translating and scaling the signs. The two contractions have absolute determinant $e^{-H}$ by the unit condition, and the vector of ones is cyclic by Vandermonde.

On $V_0$ put $u_i=\beta_0^i$. Let $Z$ be the Hausdorff limit of the zonotopes

~~~math
                          \frac1n\sum_{i=0}^{n-1}[0,u_i].
~~~

Define $`Z_*`$ by retaining only the indices $q\nmid i$ with the same normalization $1/n$. Both limits exist. More explicitly, the $u_i$ on each residue class modulo $q$ have a limiting law, the translate of Haar probability on the closure of the powers of $\beta_0^q$. This follows by geometric summation for characters and approximation by trigonometric polynomials. These laws may differ from each other. They have mean zero, and the real covariance of $`\sqrt2\,u_i`$ in each law is the identity. Indeed no neutral conjugate has $q$-th power one, and all their $q$-th powers, including the conjugates in each pair, are distinct by (1). The first and second moments follow by geometric summation, using real and imaginary parts as plane coordinates.

Thus the support functions of the zonotopes converge in every direction by averaging the positive part of the inner product. Convergence is uniform on the unit sphere by the uniform Lipschitz bound. The covariance and zero means imply that both limiting bodies have interior. In particular

~~~math
        B=E_+\times E_-\times Z,\qquad T_n A_n\subset B_{o(1)}          \tag{4}
~~~

with $B_{o(1)}$ a neighborhood of radius tending to zero. The two endpoint coordinates of a finite reading already belong to the two endpoint sets.

Every point of $`Z_*`$ is approximated to $o(1)$ by a binary sum of the unreserved $u_i/n$, uniformly over the point, even upon deleting any bounded number of additional sites. Indeed the deletions have a vanishing effect on the zonotope. Round its coefficients independently to bits of those means. The expected squared error of this rounding is $O_\beta(1/n)$.

## What the reserved progression supplies

Put $\gamma=\beta^q$, $\mathcal R_q=\mathbb Z[\gamma]$ and $h_m=\tfrac12\sum_{i=0}^{m-1}\gamma^i$. We use the [exact order-point theorem](../2026-12-19/every-compatible-order-point-and-ideal-class-at-a-fixed-binary-cardinality.md). Its unit-circle and measure hypotheses hold for $\gamma$ by (1). There is $c>0$ such that for all large $m$, every $w\in\mathcal R_q$ with

~~~math
          |\sigma(w-h_m)|\le c
            \begin{cases}
                  |\sigma\gamma|^m & |\sigma\gamma|>1,
                \\ 1 & |\sigma\gamma|\lt1,
                \\ m & |\sigma\gamma|=1
            \end{cases}                                                \tag{5}
~~~

is a binary sum of the first $m$ powers of $\gamma$. Indeed its required count class modulo $(\gamma-1)\mathcal R_q$ can be attained within a bounded distance of $m/2$, since the quotient is finite and generated additively by one.

Fix a residue class of $n$ modulo $q$ and put $r_-=0$, $r_+=(n-1)\bmod q$ in $[0,q-1]$. In the two endpoint spaces choose open balls $W_\pm$ of radius less than $c/8$ about

~~~math
                    \frac12\sum_{j\ge0} T_\pm^{r_\pm+qj}\mathbf1 .
~~~

We need a covering fact for each endpoint set. Suppress the subscript and write $T,E,W$ for the respective data. For every nonnegative multiple $a$ of $q$ and binary prefix $P=\sum_{i=0}^{a-1} e_i T^i\mathbf1$, form the open patch

~~~math
                               P+T^a W .
~~~

Their union covers almost all of $E$. To prove this let $F$ be the uncovered subset of $E$. For every $x\in F$ and every such $a$ we can write $x=P+T^a u$ with $u\in E$. Thus $x+T^a(W-u)$ is disjoint from $F$. Take a fixed bounded ball $D_0$ containing $W-E$. Then

~~~math
        |W|\,|F|\le
            \int_{D_0}|F\setminus(F-T^a v)|\,dv\longrightarrow0
~~~

by translation continuity in $L^1$ and $T^a\to0$. This proves the covering fact without an eccentricity assumption on the contraction.

Fix $\epsilon>0$. Choose finite unions $U_\pm$ of these patches with $|U_\pm|\ge(1-\epsilon)|E_\pm|$. We claim that for all sufficiently large $n$ in this residue class,

~~~math
         T_n\mathcal R\ \cap\ (U_+\times U_-\times Z_*)
                                 \subseteq T_n A_n .                  \tag{6}
~~~

Take a target $z\in\mathcal R$ in the indicated normalized region. Choose covering prefixes of lengths $a$ at the low end and $l$ at the high end. These lengths are bounded multiples of $q$, and the high prefix is read backwards. Fix their bits. In the remaining interval $[a,n-l)$ reserve the positions divisible by $q$, which are

~~~math
                a,\ a+q,\ \ldots,\ a+q(m-1)=n-l-1-r_+ .
~~~

Here $m=n/q+O(1)$. In the first and last $K$ positions of this interval set every nonreserved bit to zero. Choose $K$ large enough that $`\sum_{i\ge K}\|T_\pm^i\mathbf1\|<c/8`$ at both ends. This makes the endpoint contributions of all other choices small after the respective prefix is removed, including the opposite prefix for all large $n$.

We must also arrange the additive class modulo $\mathcal R_q$. This quotient of $\mathcal R$ is finite because the fields coincide. The action of $\beta^q$ is invertible on the quotient, so the sequence of classes of $\beta^i$ is periodic with a period divisible by $q$ after choosing a suitable multiple. These classes generate the additive group, and the positions divisible by $q$ give zero. A bounded number of full periods in the middle of the interval, using just nonreserved positions there, therefore suffices to represent every class by binary sums. Indeed repeat a period enough times to use any generator up to its additive order.

Set those correction sites aside. On the remaining free sites use the approximation to $`Z_*`$ following (4) to reach the requested neutral coordinates with error $o(n)$ before normalization. The prefixes, frozen sites and correction sites occupy only a bounded number of the indices $q\nmid i$. Choose the correction bits so the residual belongs to $\mathcal R_q$, changing the neutral error by $O(1)$. Denote the sum of all fixed choices by $z'$. Then

~~~math
                          w=\beta^{-a}(z-z')\in\mathcal R_q
~~~

because $a$ is divisible by $q$ and $\gamma$ is a unit.

We verify (5). In the contracting coordinates remove the low prefix and multiply by $T_-^{-a}$. By the patch choice the target is within $c/8$ of the infinite progression midpoint. The remaining nonreserved choices and the opposite prefix have norm less than $c/8$, and truncating the midpoint costs $o(1)$. This gives the contracting bound. At the expanding end remove the high prefix in normalized coordinates and multiply by $T_+^{-l}$. The same bounds show that $`\beta_+^{-(n-1-l-a)}(w_+-(h_m)_+)`$ has norm less than $c$. Since $`n-1-l-a=q(m-1)+r_+\le qm`$, this implies the expanding bound. Finally multiplication by $\beta^{-a}$ preserves the neutral coordinate moduli, and $h_m$ is bounded there by geometric summation. Thus the neutral error is $o(n)<cm$ for large $n$. The binary representation from (5), shifted by $a$, fills exactly the reserved positions needed to reach $z$. This proves (6).

The lattice $T_n\mathcal R$ has covolume $1/v_n$ and covering radius $O_\beta(v_n^{-1/d})$ by the [norm and successive minima argument](the-archimedean-bound-on-the-critical-coefficient.md#denominators-and-lattice-cells). The finite unions of patches and the convex body $`Z_*`$ have boundaries of measure zero. Counting cells in (6) and then letting $\epsilon$ decrease to zero gives

~~~math
              \liminf_n\frac{|A_n|}{v_n |B|}\ge\frac{|Z_*|}{|Z|}.      \tag{7}
~~~

There are only $q$ residue classes of $n$, all with the same lower bound.

## Cost of omitting one congruence class

Let $U,W$ now denote random vectors with the limiting laws of $`\sqrt2\,u_i`$ on the unreserved and reserved positions, respectively. Both laws have identity second moment matrix, and both vectors have norm $\sqrt b$. Use independent columns in each determinant below, and write $D_k$ for the expected absolute determinant of $b-k$ columns of law $U$ followed by $k$ of law $W$.

The volume of a zonotope is the sum of the absolute determinants of the subsets of generators of size equal to the dimension. Equivalently one can sum over ordered samples with replacement and divide by $b!$, since repetitions have zero determinant. Passing to the limiting laws in this formula gives

~~~math
                \frac{|Z|}{|Z_*|}
                     =\sum_{k=0}^b \binom bk (q-1)^{-k}
                                                   \frac{D_k}{D_0}.     \tag{8}
~~~

Indeed the factors $2^{-b/2}/b!$ cancel, and the unreserved columns in $`Z_*`$ have total weight $(q-1)/q$.

Condition on the first $b-k$ columns. If they are dependent both determinants vanish. Otherwise project the remaining columns to the orthogonal complement of their span. For either law the projected $k$-dimensional determinant has second moment $k!$ by expanding its square and using independence and the identity second moment matrix. For $W$ the expected absolute determinant is at most $\sqrt{k!}$. For $U$ it is at least $k!/b^{k/2}$ by Hadamard's bound on the maximum. Multiplying by the common volume of the first columns and averaging gives $D_k/D_0\le b^{k/2}/\sqrt{k!}$. Thus

~~~math
       \frac{|Z|}{|Z_*|}
          \le\sum_{k=0}^b\left(\frac{(b/(q-1)^{2/3})^k}{k!}\right)^{3/2}
          \le \exp\left(\frac{3b}{2(q-1)^{2/3}}\right).
~~~

This proves (2) by (7). The estimate does not require the powers on a single progression to have the same limiting law as the entire orbit.

## When a power identifies conjugates

Take $q=2^j$, $K=\mathbb Q(\beta)$, $F=\mathbb Q(\gamma)$ with $\gamma=\beta^q$, and $e=[K:F]$. Suppose

~~~math
                        Q=q/e\ge2,\qquad QH\le1/200 .
~~~

We prove (2) with $Q$ in place of $q$. Indeed $\ln M(\gamma)=QH$ by counting the embeddings over each embedding of $F$, so (5) still applies in $\mathcal R_q$. We will reserve $e$ residue classes modulo $q$, making the fraction of reserved sites $1/Q$.

Fix a primitive $q$-th root of unity $\zeta$. The conjugates of $\beta$ over $F$ have the form $\beta\zeta^v$ for a set $S$ of $e$ residues modulo $q$. Automorphisms over $F$ in a normal closure containing $\zeta$ act transitively on $S$ by affine maps with odd multiplier. Thus at each $i=0,\ldots,j-1$, every occupied class modulo $2^i$ has the same number of occupied children modulo $2^{i+1}$, either one or two. Call $i$ a splitting level in the latter case. Let $J$ be the set of sums of subsets of the distinct powers $2^{j-1-i}$ for splitting levels $i$. Then $|J|=e$ and

~~~math
           \sum_{a\in J}\zeta^{a(v-w)}=0
                        \quad(v,w\in S,\ v\ne w).
~~~

In fact $i=v_2(v-w)$ is a splitting level, and the factor $1+\zeta^{2^{j-1-i}(v-w)}$ vanishes in the product for the sum. The same orthogonality holds over each other embedding of $F$ by extending the embedding to the normal closure. In particular the powers $\beta^a$ for $a\in J$ form a basis of $K$ over $F$, since their matrix of relative conjugates is an orthogonal-row matrix up to nonzero column factors.

Reserve the sites with index in $J$ modulo $q$. The limiting laws on the reserved sites and on the rest still have mean zero and identity second moment matrix after the normalization by $\sqrt2$. To check this, use all the neutral embeddings, including complex conjugates. The average of $(\sigma\beta/\sigma'\beta)^i$ on each progression vanishes for distinct embeddings unless their $q$-th powers agree. In the latter case averaging over $J$ gives zero by the displayed identity. The average over the complementary classes is then zero too. The individual means vanish because no neutral conjugate has $q$-th power one. These identities include the products needed for the real covariances by pairing each coordinate with its complex conjugate. Thus the argument of (8) applies with $Q$ in place of $q$.

For completeness we verify the needed changes in (6). The lattice

~~~math
                   L=\bigoplus_{a\in J}\beta^a\mathcal R_q
~~~

has finite index in $\mathcal R$ by the basis property. It is preserved in both directions by $\beta^q$. Every reserved power belongs to $L$, so the same periodic correction using unreserved positions works modulo $L$. Choose prefix lengths $u,l$ divisible by $q$ at the low and high ends. In $[u,n-l)$ the reserved positions are $u+a+qi$ for $a\in J$, $0\le i\lt m_a$, with $qm_a=n-u-l+O(q)$. The two patch centers are now half the sums of the infinite reserved tails at the respective ends. The offsets in the low tail are $a\in J$, and those in the high tail are the residues of $n-1-a$ modulo $q$ in $[0,q-1]$. They are fixed on each residue class of $n$. The patch covering proof works with any positive radius.

Take a small number $\xi>0$, use patch radii less than $\xi/4$ and freeze enough nonreserved positions at each end to make the remaining tails there smaller than $\xi/4$. After the neutral approximation and class correction write the shifted residual as

~~~math
               w=\beta^{-u}(z-z')=\sum_{a\in J}\beta^a w_a,\qquad
                  w_a\in\mathcal R_q,\qquad
               h=\sum_{a\in J}\beta^a h_{m_a}.
~~~

As in the single-progression calculation, $w-h$ has modulus at most $\xi$ at each contracting embedding, at most $\xi|\sigma\beta|^{n-1-u-l}$ at each expanding one and $o(n)$ at each neutral one. For each embedding $\tau$ of $F$, apply the fixed inverse matrix of the entries $\sigma(\beta^a)$ for $\sigma$ over $\tau$ and $a\in J$. The moduli $|\sigma\beta|=|\tau\gamma|^{1/q}$ agree in each such fiber. Therefore the bounds on $\tau(w_a-h_{m_a})$ are respectively $O(\xi)$, $O(\xi|\tau\gamma|^{m_a})$ and $o(m_a)$, with the constants independent of both prefix lengths by the bound on $qm_a$. Choose $\xi$ small enough before taking the finite unions of patches. Now (5) applies separately to every $w_a$. Their representations occupy disjoint progressions, proving (6) and hence (2) with $Q$.

Finally as $j$ increases starting at zero, $Q$ starts at one and either stays fixed or doubles, since the field degree drops by at most a factor of two at each squaring. Also $Q$ tends to infinity since $e\le d$ for the fixed unit. For sufficiently small $H$ choose $j$ with $1/(400H)<Q\le1/(200H)$. This proves (3) without any restriction on conjugate quotients.

The proof uses a unit-circle conjugate in (5). It gives no corresponding filling estimate for units without such a conjugate. Even in the stated signature (3) bounds a coefficient in growing degree, while that coefficient remains positive at each fixed unit.

## A fixed interval of measures

One can sum the limiting coefficients at the critical power in one fixed interval. Let $\mathcal L_d$ be the monic irreducible nontorsion unit polynomials $P$ of degree $d$ with a unit-circle root and $H(P)\le1/102400$. Use $Z_n(P)$ and $s_n(P)$ at any one root as above. Then

~~~math
 \boxed{\displaystyle
     \sum_{d\ge D} d\sum_{P\in\mathcal L_d}
                  \limsup_{n\to\infty}\frac{Z_n(P)}{\ln s_n(P)}
                                \ll e^{-D/16}.}                        \tag{9}
~~~

Indeed take $Q=512$ in the last section. Then $QH\le1/200$, and $\ln(1/\delta)\le 3d/(2\cdot511^{2/3})$. The proof of [the growing-degree bound (8)](the-archimedean-bound-on-the-critical-coefficient.md#growing-degree) uses bounded log measure for the field estimates. Keeping the factor $\delta^{-6}$ there, the upper limit of the $d$-th root of each coefficient along any such sequence is at most

~~~math
                     \sqrt{\frac{32}{27e^{\gamma_{\rm E}}}}\,
                              \exp(9/511^{2/3}).
~~~

This controls the maximum at each degree by taking a maximizing polynomial when the list is nonempty. The [polynomial count](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=3) costs at most $\exp((1/204800+o(1))d)$. The combined exponent per degree satisfies

~~~math
       \tfrac12\ln(32/27)-\tfrac12\gamma_{\rm E}
                     +9/511^{2/3}+1/204800<-0.0628<-1/16.
~~~

The strict margin absorbs the factor $d$ and gives the geometric tail in (9). This concerns the coefficients after taking the width limit separately at each polynomial. The [weighted prime average (10)](the-total-contribution-of-large-degrees-to-binary-collisions.md#the-critical-moment-with-one-additional-additive-equation) gives a uniform finite-width tail with one further additive equation and allows every signature.
