# The affine and digit counts at every slow multiplier

## A comparison in the original prime group

Let $p$ be an $n$-bit prime and $x$ a multiplier of order at least $n$ modulo $p$. Put $`A_t=\sum_{i=0}^{t-1}\{0,x^i\}`$ in the additive group of the field. All logarithms below are natural. Write

~~~math
 S_t=\ln |A_t|,\quad S=S_n,\quad s=S/n,\quad
 L=\ln(1/s),\qquad J=\ln n,\qquad U=\ln|nA_n|.
~~~

Here $`qA_t`$ means digits $0,\ldots,q$. Let $F$ be the log of the smallest size of a nonempty set $D$ in the field satisfying

~~~math
       |xD\setminus D|,\quad |(xD+1)\setminus D|\ \le |D|/n.
~~~

**Theorem.** For all sufficiently small $s$, put $`E=(2S-S_{2n})/L`$. Then

~~~math
       \boxed{\displaystyle |F-U|\ll E\ln(\mathrm e U/E)+J .}          \tag{1}
~~~

In particular $F/U\to1$ whenever $s\to0$, with no minimizing assumption. There is also a sufficient test at a single binary winner per retained length. At $n=2^j$ let $`s_j`$ be the least binary rate $S/n$ over the eligible inputs. Retain $j$ if $`i^3s_i\ge j^3s_j`$ whenever $`j<i\le2j`$. To prove uniform exponential binary growth, it suffices to find an absolute $c>0$ such that at every sufficiently late retained index with $`s_j<c`$, **some** winner satisfies

~~~math
             \boxed{\displaystyle
             \max(F,U)\ge S\left(1+\frac{s_j^{1/3}}
                                        {\sqrt{\ln(1/s_j)}}\right).}  \tag{2}
~~~

The two counts in (2) are at that winner. The choice of which count supplies the gain can depend on the index. This lower bound remains unproved.

The key to (1) is to add independent digits only at a basis of selected positions along a surviving binary path. Those positions need not be consecutive.

## The volume estimates used below

We give the details of the error bounds, including a version of (1) with $E$ replaced by $X/L$. For width $t$ use the lattice of integral relations

~~~math
          \Lambda_t=\{c\in\mathbb Z^t:\ \sum_{i\lt t}c_i x^i=0\bmod p\}.
~~~

Put $u=\ln\sqrt2$. For a sublattice $R$ of codimension $r$ in $t$ positions let $\mathcal Z(R)$ be the sum of the absolute maximal minors of any basis matrix, equal to one at rank zero. Use the [weighted cost and comparisons (3)–(4)](../2026-12-23/the-recurrences-controlling-all-digit-counts-and-coverage-at-one-prime.md#weighted-cost-on-the-modular-kernel)

~~~math
      C_a(t)=\min_{R\subseteq\Lambda_t}(\mathcal H_t(R)+ar),\qquad
      \ln\mathcal Z(R)\le\mathcal H_t(R)\le\ln\mathcal Z(R)+r/2 .
~~~

For $a\ge u$ this cost is nonnegative, nondecreasing and concave in integer width $t$ starting at zero. At fixed width it is nondecreasing and concave in the price $a$, as a minimum of affine functions.

Let $`G_t`$ be the primitive gcd of the rows of the greatest-rank **ordinary** optimizer at price $u$, minimizing log covolume plus $u$ times codimension. Write $`H_t=\ln M(G_t)`$ for its log Mahler measure, $`X_t=S_t-tH_t`$, $`X=X_n`$. For $n/2\le t\le n$ we have $`s/2\le S_t/t\le2s`$ by subadditivity and monotonicity. The [common lift at that width](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree) applies since $p>2^{t-1}$ and the order is at least $t$. It gives positive $`X_t`$, ordinary codimension $`O(X_t/L)`$ and

~~~math
       X\ll 2S-S_{2n},\qquad
       X_t\le X+(n-t)s .
~~~

The second bound uses $`G_n\mid G_t`$ by nesting ordinary optimizers under shifts and $`H_n<s`$. The [formula for all images](../2026-12-23/the-weighted-cost-of-two-modular-readings.md#applying-the-formula-for-all-images) gives uniformly for integers $q\ge1$

~~~math
          \ln |qA_t|=C_{u+\ln q}(t)+O(X_t/L).                         \tag{3}
~~~

Indeed the ordinary optimizer remains optimal in the lattice of multiples of $`G_t`$, whose binary log count is $`tH_t+O(X_t)`$ by the common lift. Apply the [common metric formula (1)](../2026-12-23/one-metric-for-all-alphabets-and-all-images.md#a-minimum-of-affine-functions) to its modular image. The weighted optimizers of greatest rank contain the ordinary one, so the price $u$ and the minor comparison cost $`O(X_t/L)`$. This argument also covers widths below the bit length.

For all widths we need only the elementary upper bound

~~~math
                        \ln |q A_t|\le C_{u+\ln(q+1)}(t).             \tag{4}
~~~

To see this, project off the span of a trial $R$ to an $r$-space, with projected integer lattice $\Gamma$ and projected unit cube $K$. Then
$`\mathcal Z(R)=[R^{\rm sat}:R]\mathop{\mathrm{vol}}(K)/\det\Gamma`$
by complementary minors, where saturation is in $\mathbb Z^t$. For example, complete a basis of the saturation to a unimodular matrix. The complementary rows of the inverse transpose give quotient coordinates with lattice $\mathbb Z^r$, and the zonotope volume is the sum of their absolute maximal minors. The index contributes at most that many classes over each projected point. A measurable fundamental cell of $\Gamma$ fits in $K$ by rounding lifts coordinatewise and choosing one representative per coset. Thus $qK$ in any translate contains at most $`(q+1)^r\mathop{\mathrm{vol}}(K)/\det\Gamma`$ lattice points. This proves (4).

For the rest of the proof of (1) write $g=X/L$ and $\beta=U/g$. We have $g\gg1$, $\beta\ge L$, and

~~~math
           0\le U-S\ll gJ,\qquad L\ll\ln J .                           \tag{5}
~~~

The first upper bound follows from (3) by using the price-$`u`$ optimizer as a trial at $u+J$. The second follows from the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) since $`G_n`$ has a nontorsion factor of degree at most $n$ and log measure at most $s$.

## Changing the length and alphabet

Set $h=\lceil n/\beta\rceil$, $k=n-h$, $l=n+h$, $q=\lceil g\rceil$. Then $h/n\asymp1/\beta$ since $g\gg1$ and $U\le\ln p$. Thus $`X_k\ll X`$. We have

~~~math
                \ln |qA_k|\ge U-O(g\ln(\mathrm e \beta)).                 \tag{6}
~~~

In fact concavity in price gives
$`C_{u+J}(n)-C_{u+\ln q}(n)\le(\ln(n/q)/J)(U-S+O(g))`$
by (3). Here $\ln(n/q)\le L+\ln \beta$, and $(U-S)/g\ll\min(\beta,J)$. Use $\min(1,\beta/J)\ln J\ll\ln(\mathrm e \beta)$ by concavity of the logarithm. Shortening to $k$ costs at most $`(h/n)C_{u+J}(n)=O(g)`$ by width concavity. Applying (3) again gives (6).

For the other direction take $Q=\lceil n\beta\rceil$. The trivial doubling estimate $`\ln(|2Q A_l|/|Q A_l|)\le l\ln2`$ follows by writing each digit as the sum of a digit in $[0,Q]$ and a member of $`\{0,Q\}`$. Thus $1+l(\ln2)/Q\le(l+1)/n$ for small $s$. The [symmetric level construction (1)](../2026-12-23/symmetric-affine-levels-and-the-degree-at-retained-lengths.md#the-finite-construction) gives

~~~math
                  F\le\ln(l+1)+\ln|2Q A_l|
                      \le U+O(g\ln(\mathrm e \beta)+J).                  \tag{7}
~~~

For the second inequality use (4), then width concavity back to $n$ at a factor $l/n$. Increasing the price from $u+J$ to $u+\ln(2Q+1)$ there costs $O(g\ln(\mathrm e \beta))$ using the codimension bound.

## Independent digits on a small set of positions

For any $`1\le k<n`$, put $\rho=1-k/n$. Let $`I\subseteq\{0,\ldots,k-1\}`$ have size $r$ and write $`\psi(a)=\sum_{i\in I}a_i x^i`$. Denote by $M$ the maximum fiber size of the addition map

~~~math
      A_k\times\{0,\ldots,n-1\}^I\longrightarrow\mathbb F_p,
                       \qquad (b,a)\mapsto b+\psi(a).
~~~

For every eligible $p,x$, independently of any small rate hypothesis,

~~~math
          F\ge S_k+rJ-\ln M-r\ln(3/\rho)+\ln\rho .                   \tag{8}
~~~

Take a minimizing set $D$ of size $\exp F$. Choose $b$ uniformly in $`A_k`$ and fix one binary word for each $b$. For this word take a starting point $Y$ uniformly among the members of $D$ whose path stays in $D$ through the $k$ maps $y\mapsto xy+\epsilon$. Run the word in the order making the endpoint $W=x^kY+b$. At most $`|D|/n`$ starts are lost at each step by injectivity, so there are at least $`\rho|D|`$ choices. Independently of everything so far choose a uniform digit vector $a$ in the indicated box. Put $C=W+\psi(a)$, and use entropy in nats.

Since $\mathcal H(Y\mid b)\ge F+\ln\rho$ and $\mathcal H(Y)\le F$, we have

~~~math
 \mathcal H(C)\ge \mathcal H(C\mid Y)
    =\mathcal H(b+\psi(a)\mid Y)
    \ge S_k+rJ-\ln M+\ln\rho .
~~~

Indeed the largest atom of $b+\psi(a)$ is at most $`M/(|A_k|n^r)`$ and the information about this sum in $Y$ is at most the information about $b$.

For fixed $b$ and any $i\in I$, the endpoint $W$ lies in a translate of $x^{i+1}D$ obtained from the final $i+1$ steps. Hence $`W+x^i a_i`$ has at most $`3|D|`$ values conditionally on $b$. This uses $`|(xD+1)\setminus xD|\le2|D|/n`$, followed by adjoining consecutive translates. Independence and the entropy chain rule give

~~~math
 \begin{aligned}
  \mathcal H(C)&=\mathcal H(W)+I(a;C)
    \\ &\le F+I(a;C\mid b)
    \\ &\le F+\sum_{i\in I} I(a_i;C\mid b,a_{I\setminus\{i\}})
     \le F+r\ln(3/\rho).
 \end{aligned}
~~~

For the last step use $\mathcal H(W\mid b)=\mathcal H(Y\mid b)\ge F+\ln\rho$. This proves (8).

## Choosing the positions by a determinant

Return to the $k,q$ of (6). Use the greatest-rank optimizer $R$ for $`C_u(k)`$. Its codimension $r$ is $O(g)$ and $`\ln\mathcal Z(R)\le S_k+O(g)`$ by (3). It is saturated in the modular kernel by optimality. Its index in its full saturation is then either one or $p$, and its log covolume is at most $`S_k+O(g)<\ln p`$, so it is saturated in $\mathbb Z^k$.

Use the projected lattice $\Gamma$ and cube $K$ of (4). Reduction at $x$ is defined on $\Gamma$ since the integral kernel of this projection is exactly $R$. Choose $I$ indexing $r$ projected columns of greatest absolute determinant and work in those basis coordinates. Every $r$-column minor in these coordinates has modulus at most one. The lattice contains $\mathbb Z^r$, and $`\mathop{\mathrm{vol}}(K)/\det\Gamma=\mathcal Z(R)`$ in these coordinates as well.

Choose one lift of each member of $`qA_k`$ to the lattice in the translated $qK$ coming from the digit cube. Use the grid of half-open cubes of side $n$ in the basis coordinates with corners in $n\mathbb Z^r$. The number of occupied cells is at most

~~~math
 \begin{aligned}
     \frac{\mathop{\mathrm{vol}}(qK+[-n,n]^r)}{n^r}
        &\le \sum_{j=0}^r \binom{k}{j}\binom rj
                                  (q/n)^j2^{r-j}
        \\ &\le 3^r(1+q/n)^k\le \exp(O(g)).
 \end{aligned}                                                        \tag{9}
~~~

Indeed the union of the cells lies in a translate of the sum on the left. Expand that zonotope volume in maximal minors. The extra columns are multiples of the basis columns, so the same determinant bound applies.

Each lift splits into its cell corner, an integer digit vector $a'$ on $I$ with entries in $[0,n-1]$, and a point $z$ of $\Gamma$ in $[0,1)^r\subseteq K-K$. This is just coordinatewise rounding down. For every member $b$ of $`A_k`$ fix a binary lift $`v_b`$ in a common translate of $K$. Thus all possible sums $`z+v_b`$ lie in a translate of $3K$ and by the fundamental cell argument their number is at most $4^r\mathcal Z(R)$.

Take all pairs $(b,a)$ in one largest fiber of (8). For each pair and each chosen lift from $`qA_k`$ record its cell corner, $`z+v_b`$, and $a'+a$. This is injective. Adding and reducing the three entries and subtracting the fixed fiber value recovers the member of $`qA_k`$. Its chosen lift is now known and so are $b$ and $a$. Therefore

~~~math
                M |qA_k|\le e^{O(g)} 4^r\mathcal Z(R)(2n)^r .
~~~

Combining with (8) and $\rho\asymp1/\beta$ where $\beta=U/g$ gives $`F\ge\ln|qA_k|-O(g\ln(\mathrm e \beta))`$. Equations (6) and (7) prove (1) with $g=X/L$ in place of $E$. Since $g\ll E\le S/L$, monotonicity of $t\ln(\mathrm e U/t)$ for $`0<t\le U`$ proves (1) as stated. In particular $J=o(S)$ by (5) and $S\ge n\exp(-O(\ln J))$, giving the claimed relative comparison.

## A test at a binary winner

Suppose uniform exponential growth fails. Then $`s_j\to0`$ and $`j^3 s_j\to\infty`$ by the [ordinary growth criterion and degree bound](../2026-12-23/doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum). Thus there are arbitrarily late retained indices, for example successive tail minima of $`j^3s_j`$.

At any binary winner at such an index let $`s=s_j`$. The [retained lift](../2026-12-23/an-upper-bound-on-doubling-at-the-retained-lengths.md#the-bounds) and the [uniform affine and digit estimates (2)–(4)](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate) give

~~~math
 \begin{aligned}
  &X\ll S/J,\qquad d\ll X s^{1/3}/L,\qquad dJ=o(S),
  \\ &\max(F,U)\le S+dJ+O(d+\sqrt{dXsL}+Xs+J)
                        \le S+O(Ss^{1/3}/L).
 \end{aligned}
~~~

Here $d$ is the degree of the marked irreducible polynomial. The digits through $n$ lift since $`nH_n+2dJ=o(n)`$. The last estimate uses $L\ll\ln J$ and $s\ge J^{-O(1)}$. This contradicts (2) since $L\to\infty$.

The test asks for a gain over a binary winner. Equation (1) compares two other counts to one another and supplies no such lower bound on their gain. In particular, the uniform binary rate remains open.

## Comparing the two independently minimized costs

Write $`M=n s_j`$ and take separate minima $`F_*,U_*`$ of $F,U$ over the same $n$-bit inputs. Set $`V=\min(F_*,U_*)`$. Along retained indices with $`s_j\to0`$, put

~~~math
                 A=V-M+\frac{n(\ln J)^3}{J^4}.
~~~

Then

~~~math
         \boxed{\displaystyle
        |F_*-U_*|\ll \left(s_j+\frac{\ln J}{J}\right)A.}             \tag{10}
~~~

This estimates the disagreement relative to the actual gain plus the scale of the [earlier sufficient upper bound](the-affine-minimum-and-three-binary-counts.md#an-ordinary-digit-test-at-the-same-precision). The gain can be larger than that scale. We do not prescribe its size.

To prove (10), take an input winning the smaller minimum. Both minima are at most $(1+o(1))M$ by the binary winner estimate. Also $S\le U$ and $S\le F+\ln(2n)$ by the [path bound](../2026-12-23/the-extra-cost-of-almost-invariance-under-two-affine-maps.md#the-finite-bound). Thus $A\gg n(\ln J)^3/J^4$, $S\sim M$ and (1) gives $U\sim F\sim M$ at this input.

By the [degree comparison at retained lengths](the-affine-minimum-and-three-binary-counts.md#transferring-the-shorter-winner-to-the-original-length), every nontorsion unit of degree at most $n$ has log measure at least $`(1-o(1))s_j`$. Since $`H_n\le s\sim s_j`$, the common lift $`G_n`$ has just one nontorsion factor $P$ with multiplicity one. This factor is marked, meaning that $P(x)=0\bmod p$, since no cyclotomic factor of $`G_n`$ is marked. Write $d=\deg P$. We have $`H_n=\ln M(P)\sim s`$ and $X=o(S)$.

We need $dJ=o(S)$ before using the digit estimate. The [finite list (1)](../2026-12-23/the-recurrences-controlling-all-digit-counts-and-coverage-at-one-prime.md#two-quantities-from-the-same-finite-list) gives
$U\ge S+dJ-O(X/L)$.
Indeed the term $\ln p$ cannot minimize since $U=o(n)$, and each marked divisor in the formula contains $P$. Its log zonotope volume is at least $S-O(X/L)$ by the same formula at digit parameter one. This proves the required bound on $dJ$. Norm comparison now transfers all partitions through width $2n$ for digits through $n^2$, since $`2nH_n+3dJ=o(n)`$. In particular $X\ll dJ$ by norm packing at the unit, using embedding radii $`n\max(1,|\alpha_i|)^n`$ and norm at least one for nonzero differences.

For clarity we justify using the [uniform estimates (2)–(4)](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate) for this winner, even if the two-block hypothesis there is unavailable. We have $X=o(S)$, $dL\ll Xs^{1/3}$ by (1) of the [binary prefix note](a-three-sevenths-bound-for-binary-prefixes.md#the-common-lift-at-the-prime) with its proof in terms of $X$, and $`E_P(n)\ll X`$ by [cyclotomic removal](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#the-polynomial-comparison) applied to $`G_n`$. The last notation denotes log shift volume less the linear measure term. In [choosing the stable multiple](../2026-12-23/retained-ordinary-minima-at-arbitrarily-slow-rates.md#choosing-a-stable-multiple), the two further uses of minimality exclude a unit of log measure at most $`H_n/2`$ from a prime degree drop and a nontorsion factor of log measure below $s/2$ at an auxiliary width $O(X/s)=o(n)$. Both follow from the degree comparison above, since all these degrees are at most $n$. These are exactly the inputs to the [shorter-width and fiber argument](the-affine-minimum-at-logarithmic-precision.md#the-cost-at-a-shorter-width). The length requirement $n\gg X/s$ holds with ratio tending to infinity, and the required norm transfers hold as just shown. Hence, with $R=d+\sqrt{dXsL}+Xs$,

~~~math
             U=S+dJ+O(R),\qquad
             F=S+dJ+O(R+d\ln(\mathrm e n/d)+J).
~~~

Now $`R\ll dJ(s_j+(\ln J)/J)`$ by $X\ll dJ$ and arithmetic-geometric mean. We claim $dJ=O(A)$. This already holds for $d\le A/J$. Otherwise $\ln(\mathrm e n/d)=O(\ln J)$ since $A\gg n(\ln J)^3/J^4$. Using the formula for the winning quantity and $S\ge M$ gives the claim by absorption. Monotonicity then gives $d\ln(\mathrm e n/d)\ll A(\ln J)/J$ in either case. The other minimum is at most its value on this same input, proving (10).
