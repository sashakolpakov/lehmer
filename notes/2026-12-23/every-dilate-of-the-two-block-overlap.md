# Every dilate of the two-block overlap

## A bound on every line and every projective family of slopes

At an $n^3$-bit prime take a multiplier of order at least $n^3$ minimizing the number of distinct binary sums on the first $n$ powers, over all such pairs. Use its [winning lift](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial) to a nontorsion algebraic unit $\alpha$ with minimal polynomial $P$, field $K=\mathbb Q(\alpha)$ and degree $d$. In this field write

~~~math
 \begin{aligned}
    A_v&=\sum_{i=0}^{v-1}\{0,\alpha^i\},\qquad S_v=\ln|A_v|,
    \qquad A=A_n,\quad S=S_n,\quad s=S/n,\quad \ell=\ln(1/s),
    \\ D&=\alpha^{-n}(A-A)\cap(A-A),\qquad b=\ln |D|,
    \qquad Z=2S-S_{2n}.
 \end{aligned}
~~~

Include zero in $D$. Write $r(v)$ for the minimum log count per site at length $v$, using its own primes. For $y\in K$ put

~~~math
   M(y)=\max_{z\in K}\#\{(u,v)\in D^2:u+yv=z\},\qquad
   H_K(y)=\ln a+\sum_{\sigma:K\hookrightarrow\mathbb C}
                           \ln\max(1,|\sigma y|),
~~~

where $a$ is positive and $`a\prod_\sigma(X-\sigma y)`$ is primitive integral. Thus this field height counts embeddings with multiplicity and includes the denominator.

**Theorem.** For some absolute $c>0$ suppose $n$ sufficiently large, $s$ sufficiently small and $r(8n)>(1-c)s$. Then for **every** $y\in K$

~~~math
 \boxed{\begin{aligned}
   \ln |D+yD|&\ge b+\min(b,H_K(y))-O(b/\ell),
   \\ \ln M(y)&\le (b-H_K(y))_++O(b/\ell).
 \end{aligned}}                                                       \tag{1}
~~~

For every invertible fractional linear transformation $\psi$ over $K$, omitting its pole,

~~~math
             \boxed{\displaystyle
                \sum_{y\in\psi(D)} M(y)\le \exp(b+O(b/\ell)).}         \tag{2}
~~~

Both bounds transfer to the winning prime. For (1) use the unique ratio lift of a slope with $M(y)>1$, explained below. A slope giving an injective map already attains the strongest conclusion. Formula (2) needs no choice of lifts in its statement. Thus in each projective family, for every fixed $\epsilon>0$ at most $\exp((1-\epsilon)b+O(b/\ell))$ slopes admit even one line containing $e^{\epsilon b}$ points of $D^2$.

For instance, for any function $f$ and any $w$ the equation $u+zv=f(z)+w$ has at most $\exp(b+O(b/\ell))$ solutions with $u,v,z\in D$. Taking $f=0$ gives $`|D+D D|\ge\exp(2b-O(b/\ell))`$ by counting all triples. The bound on a single fiber is sharp up to the error in the exponent, since setting $z=0$ already supplies $`|D|`$ solutions at $w=0$.

There is a second sufficient condition, independent of future minimum rates. Write $`F_v`$ for the monic gcd of the [weighted optimizer](a-submodular-formula-for-all-alphabets.md#one-chain-of-polynomial-divisors) at price $\ln\sqrt2$ in the scalar kernel at $\alpha$. If the multiplicity of $P$ is the same in $`F_n`$ and $`F_{3n}`$, both (1) and (2) hold with error $O(s^\eta b)$ in logarithms for some absolute $\eta>0$. This includes $`P^2\nmid F_n`$. Bound (8) below applies without either condition.

## Four words and their common cost

Write $k$ for the codimension of the greatest-rank **ordinary** optimizer at width $n$ and the same price. We use the [rank estimate (4)](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial) and [overlap bound (7)](two-products-of-adjacent-block-overlaps-and-the-abel-sum.md#growth-of-each-factor-under-addition). With an absolute $\eta>0$ which we may decrease,

~~~math
     d\le\deg F_n\le k\ll s^\eta b,\qquad
     b=Z+O(s^\eta b),\qquad
     \ln |jD|\le b+O(s^\eta b\ln(2j))\quad(j\ge1).                    \tag{3}
~~~

It suffices to prove the first inequality of (1) for $y\ne0$. Indeed add each pair in a largest fiber to a chosen representative of each output. The resulting pair determines the output up to the fixed fiber value and then determines the added pair. Thus $`M(y)|D+yD|\le |2D|^2`$. For $y=0$ both inequalities hold directly.

Put $q=n+4k$ and use the following output set on four words,

~~~math
    Y=\{(a+\alpha^q b',c'+\alpha^q d',b'+yd'):
                             a,b',c',d'\in A\}.
~~~

For fixed first two outputs, subtracting one choice from all the others puts the third output differences in $D'+yD'$ with $`D'=\alpha^{-q}(A_q-A_q)\cap(A-A)`$. We have $D\subseteq D'$ and $`\ln|D'+D|\le b+O(s^\eta b)`$ by the same overlap bound at lengths $q,n$, since $`S_q+S-S_{q+n}\le Z+4k\ln2`$. Applying the Ruzsa triangle inequality twice and using symmetry gives $`|D'+yD'|\le |D'+D|^2|D+yD|/|D|^2`$. Therefore

~~~math
              \ln |D+yD|\ge\ln|Y|-2S_{n+q}-O(s^\eta b).                \tag{4}
~~~

For a rational row space $U$ write $h(U)$ for the log volume of a centered unit cube evaluated on an integer basis of $U\cap\mathbb Z^a$ in its ambient coordinates. This is the [log absolute minor sum](heights-under-iteration-of-a-linear-relation.md#the-expansion-and-the-middle-space). We will use the following elementary observation. If $U$ has dimension $t$, its evaluation on binary inputs takes at most $2^t e^{h(U)}$ distinct values. Choose $t$ independent columns of the integral evaluation matrix, of absolute determinant $l$. Within each of the $l$ cosets in $\mathbb Z^t$ modulo their lattice, translate the corresponding half-open parallelepiped by the distinct values. These translates have volume $l$ apiece and disjoint interiors in a translate of twice the original output body. Sum the resulting bound over the cosets. In particular if $U$ contains rows distinguishing a set of binary outputs, its height is at least the log count of those outputs minus $t\ln2$.

Use at every width $v\ge n$ the same three linear readings as for $Y$, with exponent $q$ fixed. Let $`R_v`$ be the greatest-rank weighted optimizer in their joint kernel, and take $m\in[n,q]$ with equal codimensions at $m$ and $m+1$. Indeed each scalar optimizer embeds in each separate channel by submodularity. It uses both endpoints by translation and uniqueness. Both simultaneous translates embed at the next width, with rank growth at least four from the endpoint ranks, so the codimension is nonincreasing from at most $4k$. Put $`W=R_m^\perp`$ in four length-$`m`$ blocks. We have

~~~math
                       \ln|Y|\ge h(W)-O(s^\eta b).                      \tag{5}
~~~

This follows by the [pair cost comparison (4)](a-sharp-cutoff-for-zero-paths-and-greedy-codes.md#the-cost-of-the-pair-kernel) with four channels. In detail, interleave the four scalar kernels to give the kernel of $P(X^4)$ in $4n$ places. By the direct sum argument there its ordinary optimizer is four copies of the scalar one, the codimension is $4k$ and the excess is $4X$ with $X\ll Z$ the scalar ordinary excess. The [common metric formula (1)](one-metric-for-all-alphabets-and-all-images.md#a-minimum-of-affine-functions) in the larger joint kernel has error $O(k+s^{1/48}X)$. The weighted optimizer contains those four copies by [submodularity and scalar inclusion (4)–(6)](a-submodular-formula-for-all-alphabets.md#exact-submodularity-and-shift-inclusion), and at width $n$ the weighted cost differs from the log absolute minor sum by $O(k)$ on this restricted family. Padding this trial from $n$ to $m$ costs $O(k)$, so the minimum weighted cost at $m$ is at most $`\ln|Y|+O(s^\eta b)`$. The kernel is saturated, hence so is its optimizer, and complementary minors identify the log absolute minor sum at $m$ with $h(W)$.

## Iterating with the two words kept together

Put $`F=F_n`$. For $R\mid F$ use $`V_R`$ for the length-$`m`$ sequences satisfying recurrence $R$, with $T$ the forward shift on their bi-infinite extensions. At the consecutive equality, $W$ is rational, lies in $`V_F^4`$ and is invariant under simultaneous shifts. Indeed the [restriction argument for the invariant spaces](the-two-projections-of-a-pair-recurrence.md#the-invariant-spaces) applies verbatim to four channels. The initial and final restrictions from $`R_{m+1}^\perp`$ to $W$ are isomorphisms by the endpoint ranks. Sliding the window gives sequences killed by each scalar optimizer row and hence by $`F_m\mid F`$. Every rational shift-invariant subspace of $`V_F`$ is a $`V_R`$ for a monic integral divisor $R$.

Regard $W$ as a relation between two **pairs** of sequences. In one pair write
$`G_R=\{(v,T^qv):v\in V_R\}`$. With $`B=F_{m+q}`$ we claim

~~~math
    G_B\oplus G_B\subseteq W,\qquad
    ((0,v),(0,M_y v))\in W\quad(v\in V_P),                             \tag{6}
~~~

where $`M_y=g(T)`$ on $`V_P`$ for $g\in\mathbb Q[X]$ with $g(\alpha)=y$. Indeed pad each pair into the two disjoint blocks at $0,q$ in a word of length $m+q$. The padded optimizer lies in the sum of two scalar optimizers in disjoint coordinates, by inclusion under enlarging the kernel and the direct sum property. To see the latter, intersect any trial with one block and project onto the other. At fixed weights the two Gram covolumes multiply to at most the original one, the weight penalties add and the ranks add. Taking infima gives the lower bound and taking a direct sum attains it, with maximal rank for the sum of maximal ranks. Thus each combined polynomial in either pair is divisible by $B$, giving the first assertion. The third reading in the joint kernel gives the second by testing divisibility by $P$ against recurrence sequences. In particular each projection of $W$ onto a pair contains $`V_P^2`$, since $P\mid B$ and $`M_y`$ is invertible there.

Define $\phi(v,w)=w-T^qv$ and $E=(\phi\oplus\phi)W$. This is a rational shift-invariant relation containing the graph of $`M_y`$ on $`V_P`$. First suppose that neither of its two single-coordinate spaces contains $`V_P`$. We prove

~~~math
                h(W)\ge 2S+S_{n+q}+H_K(y)-O(k).                      \tag{7}
~~~

Write $W^{(j)},E^{(j)}$ for $j$-fold compositions. Matching the middle pairs in $W^{(j)}\oplus W$ and projecting onto the outer pairs gives

~~~math
 \begin{aligned}
  h(W^{(j+1)})+h(\pi_2 W^{(j)}+\pi_1 W)+h(L_j)
    &\le h(W^{(j)})+h(W)+O(k),
  \\ L_j&=\{(0,u,u,0):(0,u)\in W^{(j)},\ (u,0)\in W\}.
 \end{aligned}
~~~

Here $`\pi_i`$ projects onto the indicated pair and the zeros in $`L_j`$ are pairs. This is the [composition inequality (2)–(3)](heights-under-iteration-of-a-linear-relation.md#composition-and-the-two-projections) retaining the second kernel, with dimensions at most $4k$ for each relation. The middle sum contains $`V_P^2`$ and $`L_j`$ contains the diagonal copy of $`G_P`$ by (6), using zero at all earlier steps. The binary evaluation bound before (5) gives

~~~math
       h(\pi_2 W^{(j)}+\pi_1 W)\ge 2S-O(k),\qquad
       h(L_j)\ge S_{n+q}-O(k).
~~~

For the second inequality, vary just one middle pair. It distinguishes the outputs of two length-$`m`$ blocks at $0,q$ by the rows of $`G_P`$. Filling their gap of at most $4k$ positions gives the full word through $m+q$.

On the other hand $(\phi\oplus\phi)W^{(j)}\subseteq E^{(j)}$. The [primary graph argument (6)–(7)](heights-under-iteration-of-a-linear-relation.md#the-graph-of-a-power-on-the-marked-recurrence) gives $`E^{(j)}\cap V_P^2`$ equal to the graph of $`M_{y^j}`$, of height at least $`j H_K(y)`$. Consequently

~~~math
 W^{(j)}\cap\big((0\oplus V_P)\oplus(0\oplus V_P)\big)
      =\{((0,v),(0,M_{y^j}v)):v\in V_P\}.
~~~

The reverse inclusion follows by iterating (6). The intersection inequality in the same argument gives $`h(W^{(j)})\ge jH_K(y)-2h(V_P)-O(k)`$. Iterating the upper bound, dividing by $j$ and taking $j\to\infty$ with the original data fixed proves (7).

Equations (4), (5), (7) and $`S_{n+q}\le2S-Z+O(k)`$ give (1) with error $O(s^\eta b)$ in this case.

## When the difference relation has a single-coordinate space

If either single-coordinate space of $E$ contains $`V_P`$, then both do by the graph and invertibility, so $`V_P^2\subseteq E`$. First suppose $P$ has the same multiplicity in $F$ and $`F_{3n}`$. Since $m+q\le3n$ and $`F_{3n}\mid B\mid F`$, it has this multiplicity in $B$ as well. Lift each element of $`V_P^2`$ through $\phi\oplus\phi$ to $W$ and project the lift to the $P$-primary part by a polynomial in the simultaneous shift. Its first entries in each pair are now in $`V_B`$. Subtracting the corresponding elements of $`G_B\oplus G_B`$ gives the lift with those entries zero. Together with (6) this gives $`V_P^4\subseteq W`$, whence $h(W)\ge4S-O(k)$ by binary evaluation. This proves (1) with the stronger error by (3)–(5).

For arbitrary multiplicities write $`H_R=\ln M(R)`$ for log Mahler measure and $`Y_0=S-nH_F`$. We prove the unconditional bound

~~~math
       \ln|D+yD|\ge
          \min\{b+\min(b,H_K(y)),\, 2Y_0\} - O(b/\ell).               \tag{8}
~~~

Only the case $`V_P^2\subseteq E`$ is left. Let $`K_R(m)`$ be the image of the centered unit cube under remaindering modulo $R$ in the power basis, and $`U_R`$ multiplication by the variable. Put

~~~math
                    L=K_F(m)\cap U_F^{-q}K_F(m).
~~~

For $R\mid F$ let $`\rho_R`$ be reduction from $F$ to $R$. By the [projection formula (5)–(6)](what-can-happen-to-a-greedy-code-at-an-exceptional-length.md#projecting-an-intersection), whenever $P\mid R$,

~~~math
       \ln\mathop{\mathrm{vol}}(\rho_R L)
          =\ln\mathop{\mathrm{vol}}K_R(m)-qH_R+O(b/\ell)
          \ge Y_0-O(b/\ell).                                         \tag{9}
~~~

The proof there applies unchanged for $m\le n+4k$, since $m\le q\le2n$ and the volume increment to $m+q$ still uses at most two doublings. We used $k\ll s^\eta b$, $`H_R\le H_F\le s`$ and the $e^S$ distinct readings at $\alpha$.

Start an integer basis of $W$ with a basis of the kernel of $\phi\oplus\phi$ there, possible by saturation. The log volume of the first outputs is at least $`2S_{n+q}-O(k)`$ by the binary evaluation argument for $`G_P`$ applied to both pairs. For the central fiber take inputs in each pair with remainders $`(-U_F^q u,u)`$ modulo $F$, independently with $u\in L$. These inputs exist by definition. A row $(v,w)$ then evaluates as the pairing of $\phi(v,w)$ with $u$, since $T$ is adjoint to $`U_F`$ in initial-value coordinates. The remaining basis rows map to a full-rank sublattice of the integer rows of $E$, of index at least one. Thus the central fiber has volume at least that of evaluating $L^2$ on an integer basis of $E$.

To bound this last volume, project $E$ onto its second channel. Its kernel and image in the respective single channels are $`V_{R_1},V_{R_2}`$ with $`P\mid R_i\mid F`$. Start a lattice basis with the kernel. The first output body is $`\rho_{R_1}L`$ in integral initial-value coordinates. In its central fiber set the first input to zero and vary the second. This gives volume at least $`\mathop{\mathrm{vol}}(\rho_{R_2}L)`$ by the same index argument. Each splitting loses $O(k)$ in log volume, since over half the projected body every fiber contains a translate of half the central section by convexity. Hence (9) gives

~~~math
                h(W)\ge2S_{n+q}+2Y_0-O(b/\ell).
~~~

This proves (8). Under the rate hypothesis in the theorem the [slope comparison (6)](a-sharp-cutoff-for-zero-paths-and-greedy-codes.md#separating-the-two-counts) gives $`Y_0=b+O(b/\ell)`$, completing (1).

## How many slopes have low height

We prove a bound with no hypothesis on later minima or multiplicities. For any invertible projective transformation $\psi$ over $K$, omit its pole and put $\mathcal Y=\psi(D)$. Then

~~~math
          \ln\big(1+\#\{y\in\mathcal Y:H_K(y)\le t\}\big)
                     \le t+O(s^\eta b)\qquad(0\le t\le b),           \tag{10}
~~~

decreasing $\eta$ if necessary. We use the usual unnormalized ideal valuation $`v_{\mathfrak p}`$, and absolute ideal norm $N$. For $y\ne0$ write $(y)=\mathfrak a/\mathfrak d$ with coprime integral ideals. The integer $a$ in $`H_K(y)`$ equals $N\mathfrak d$. Indeed at a rational prime $l$ take the maximum coefficient norm of the primitive polynomial in the definition over an algebraic closure of $`\mathbb Q_l`$. This norm is one and is multiplicative by scaling to norm one and reducing the product. Factoring into linear factors gives

~~~math
       v_l(a)=\sum_{\mathfrak p\mid l} f_{\mathfrak p}
                                         (-v_{\mathfrak p}(y))_+ ,
~~~

where $`f_{\mathfrak p}`$ is the residue degree. A place of ramification index $e$ contributes $`ef_{\mathfrak p}`$ embeddings with valuation $`v_{\mathfrak p}/e`$. This proves the identity, and the product formula gives $`\ln N\mathfrak a\le H_K(y)`$ as well as $`\ln N\mathfrak d\le H_K(y)`$. In particular $`H_K(1/y)=H_K(y)`$. Heights are subadditive under products and under sums with an extra $d\ln2$ by the triangle inequalities at all places.

We may discard zero and suppose at least three distinct slopes have height at most $t$. Write

~~~math
           y=\psi(z)=\frac{a_0+a_1 z}{c_0+c_1 z},\qquad z\in D,
           \qquad \delta=a_0c_1-a_1c_0\ne0 .
~~~

Replace $\psi$ by its reciprocal on the nonzero finite values if necessary to have $`a_1\ne0`$. We may choose all four coefficients and $\delta$ with height $O(b+d\ln(2k))$. Indeed the [radial bound (8)](the-volume-of-the-projected-cube-from-the-radial-lengths.md#products-with-no-error-proportional-to-the-square-root-of-the-length) gives this bound on $`H_K(z)`$ for $z\in D$, since its proof bounds each conjugate by a number at least one and $z$ is integral. For the three chosen pairs $(z,y)$ use the signed maximal minors of the three rows $(1,z,-y,-zy)$ as coefficients. The rows have rank three by uniqueness of a projectivity on three distinct inputs and outputs. Explicitly, cross multiplication against the given transformation gives a quadratic vanishing at three points for any other solution, so the two linear forms must be a common scalar multiple of the original pair. The height bound follows by the sum and product rules.

Write $`u=a_0+a_1 z`$ and $`v=c_0+c_1z`$. For every prime ideal let $`m_{\mathfrak p}`$ be the minimum valuation of the four coefficients, with valuation $+\infty$ for zeros. Since $z$ is integral and $`c_1u-a_1v=\delta`$,

~~~math
 \begin{aligned}
      v_{\mathfrak p}(u)
         &=(v_{\mathfrak p}(y))_+ + \min(v_{\mathfrak p}(u),v_{\mathfrak p}(v)),
      \\ m_{\mathfrak p}
         &\le \min(v_{\mathfrak p}(u),v_{\mathfrak p}(v))
                              \le v_{\mathfrak p}(\delta)-m_{\mathfrak p}.
 \end{aligned}
~~~

Over $N\mathfrak p>\sqrt d$, the sum of lengths of these integer intervals is $O((b+d\ln(2k))/\ln d)=O(s^\eta b)$. Indeed sum the absolute valuations of the nonzero coefficients and determinant using the numerator and denominator estimates. The last bound uses $1/\ln d\ll s^{1/3}$ and $d\ln(2k)/\ln d\ll k$ as in the radial bound. Consequently, after fixing $\mathfrak a$ for $y$, the valuations of $u$ at all these primes have at most $\exp(O(s^\eta b))$ choices since $1+j\le2^j$ for integer $j\ge0$.

For the remaining primes and all embeddings simultaneously, record the valuations and the integers $`\lfloor\log_2|\sigma u|\rfloor`$. There are $O(d)$ places by the [small-prime bound (2)](../2026-12-16/products-after-arbitrary-translations-of-ordinary-binary-sums.md#small-prime-ideals-in-the-field-generated-by-a-unit). The [bin estimate (8)](products-in-the-overlap-of-two-binary-blocks.md#all-nonzero-factors-without-choosing-a-subset) bounds the log number of vectors by

~~~math
                        O\left(\frac{\ln|2^J D|}{J}+dJ\right).
~~~

Its proof applies to the nonzero values on the affine set $`a_0+a_1D`$. Indeed for each choice of signs the signed sum of $2^J$ samples is in a fixed translate of $`a_1(2^J D)`$ by symmetry. This gives precisely the same final conditional entropy bound. The placewise argument uses only the triangle inequalities, allowing negative valuations. Taking $J=\lceil s^{-\eta/2}\rceil$ with the exponent in (3) gives $O(s^{\eta/2}b)$, so decrease the final exponent accordingly.

Once the principal ideal of $u$ and its archimedean bins are fixed, there are at most $5^d$ choices for $u$. Divide by one such element. The resulting units have all absolute values at most two, and in the maximum norm across embeddings distinct units have distance at least one by integrality of the norm of their difference. Packing half-radius balls in real dimension $d$ gives the claim. Each $u$ determines $z$ since $`a_1\ne0`$.

Finally for $w=1+s^\eta$ the number of possible $\mathfrak a$ of norm at most $e^t$ is bounded by

~~~math
          e^{wt}\prod_{\mathfrak p}(1-(N\mathfrak p)^{-w})^{-1}
                 \le e^{wt}\zeta(w)^d\le e^{wt}(1+s^{-\eta})^d.
~~~

There are at most $d$ primes above each rational prime. Since $d\le k$, the log loss is $O(s^{\eta'}b)$ for a smaller positive exponent $\eta'$. This proves (10), with constant factors absorbed since $1\le k\ll s^\eta b$ in (3).

Apply (1) and (10) in each height interval $[j,j+1)$ below $b$, truncating the last interval at $b$. Each contributes at most $\exp(b+O(b/\ell))$ to the sum of $M(y)$. For heights at least $b$ the same bound holds in total by $`|\mathcal Y|\le e^b`$. Since $\ln(2+b)=O(s^\eta b)$ on decreasing $\eta$ by (3), this proves (2) for every projective family, with error $O(s^\eta b)$ under the equal multiplicity condition.

## All families at the winning prime

Reduction preserves $D$ bijectively by the [signed norm test](two-products-of-adjacent-block-overlaps-and-the-abel-sum.md#growth-of-each-factor-under-addition). It also preserves zero tests for any polynomial expression in these elements of bounded total degree with bounded integral coefficients and a bounded number of terms. Indeed each member has a signed word of length $n$. A nonzero value has log absolute norm at most $`O(d\ln(2n)+nH_P)<\ln p`$ by substitution, since $`H_P\le s`$ and $d\le n$.

A slope with $M(y)>1$ is a ratio of two differences from $D$, with denominator nonzero. All such representations lift to the same element by cross multiplication and the norm test. At that lift the entire partition of $D^2$ by $u+yv$ is preserved. This proves (1) at the prime in the stated sense.

For a projective transformation at the prime, count the slopes with $M(y)>1$. If there are at most two, (2) holds immediately since the others contribute at most $`|D|`$ in total. Otherwise take three of them, lift their ratios and use the minors above to define a projectivity over $K$. It reduces to the original one since the three pairs remain distinct. Every further colliding slope lifts to the value of this same projectivity at the corresponding lifted input. Indeed the equation obtained by cross multiplication and clearing the ratio denominators is one of the bounded polynomial tests just proved. Thus these slopes contribute at most the full field sum, and the injective slopes cost at most another $`|D|`$. This completes the proof.
