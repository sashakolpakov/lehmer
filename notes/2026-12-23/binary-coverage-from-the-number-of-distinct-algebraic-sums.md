# Binary coverage from the number of distinct algebraic sums

## A threshold for the ordinary digits

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ with minimal polynomial $P$ and $H=\ln M(P)$. Write $O=\mathbb Z[\alpha]$. Use the same $m$ positions for every count and put

~~~math
 B=\sum_{i=0}^{m-1}\{0,\alpha^i\},\qquad
 S_j=\ln|jB|,\qquad S=S_1 .
~~~

Here $jB$ uses digits from zero through $j$. Let $I$ be any ideal of finite index $q$ in $O$. We require that in each residue field of $O/I$ the order of $\alpha$ exceeds $d^3$. Write $`B_I`$ for the image of $B$ modulo $I$.

**Theorem 1.** There are absolute constants $`h_0>0`$ and $C$ such that for $`0<H\le h_0`$, $m\ge d^{4/3}$ and every integer $j\ge1$,

~~~math
 \boxed{\begin{aligned}
  \min(S_j,\ln q)-Cd &\le \ln |jB_I| \le \min(S_j,\ln q),
  \\ S_j\ge\ln q+Cd &\ \Longrightarrow\  jB_I=O/I .
 \end{aligned}}                                                     \tag{1}
~~~

The second conclusion gives every residue, even for binary digits. For the number $`N_j(u)`$ of **distinct algebraic readings** from $jB$ above $u\in O/I$ we have

~~~math
 \begin{aligned}
   N_j(u)&\le\exp((S_j-\ln q)_++Cd),
   \\ N_j(u)&\ge\exp(S_j-\ln q-Cd)
                     \qquad(S_j\ge\ln q+Cd).
 \end{aligned}                                                       \tag{2}
~~~

Constants may be increased throughout. In particular, the same bounds hold for every depth $a$ of the specified lift $`y_a`$ of a simple root $x$ of $P$ modulo $p$ of order exceeding $d^3$. Use $`I=\ker(\alpha\mapsto y_a\bmod p^a)`$, $q=p^a$. Products of distinct such prime powers also work, with one word supplying all the residues.

The input $S$ can itself be read at the second digit near the first split. We show below that outside an $O(n^{-2})$ fraction of $n$-bit primes [the first split at the specified lift and full binary coverage of the first digit](#the-first-split-and-full-coverage-at-the-same-prime) are within $O((d+\ln n)/H)$ positions of each other for all these sources of degree at most $n^{2/3}$ simultaneously.

The proof compares with actual support. For example, the elementary estimate $S\le mH+d\ln(8m)$ can lose much more than $Cd$. The dependence on $H$ in the resulting length bound remains important.

## A recurrence usable at every later width

We record why the auxiliary polynomial needed here has degree only $O(d)$. All constants below are absolute. Fix a sufficiently small constant $`0<\lambda\le10^{-5}`$, to be specified by the covering estimate, and choose $`h_0<\lambda/4`$. We may assume $d$ sufficiently large by reducing $`h_0`$ using finiteness in bounded degree.

There is a monic $Q=PA$, where $A$ is a product of cyclotomic polynomials, such that $D=\deg Q=O(d)$ and some $l=O(d^{7/6})$ has the following properties. For the lattice $`T_Q(v)`$ of integer multiples of $Q$ fitting on $v$ sites,

~~~math
 \begin{aligned}
  \ln\det U&\ge-\lambda\,\mathrm{rank}\,U
            &&(U\subseteq T_Q(l)^\vee),
  \\ \ln\det T_Q(v+1)-\ln\det T_Q(v)&\le\lambda
            &&(v\ge l).
 \end{aligned}                                                       \tag{3}
~~~

Duals are in the span. Here and below determinants of lattices are covolumes.

Indeed use the [consecutive-width construction](a-stable-recurrence-with-few-extra-roots.md#finding-a-stable-pair-of-widths) on $[M,2M]$ with $M=\lceil d^{7/6}\rceil$ at the fixed price $\lambda$. Write $`E_F(t)=\ln\det T_F(t+\deg F)-t\ln M(F)`$. The Vandermonde bound gives $`E_P(2M)\ll d\ln d`$. Thus the optimizing codimension is at most $d+(vH+O(d\ln d))/\lambda$ at width $v$. In particular it is less than $M$ throughout, so a consecutive pair of equal codimensions exists by nesting, with first width $l$. The comparison with $`T_P(l)`$ gives

~~~math
   E_Q(l-D)+(\lambda-H)(D-d)+(l-D)(\ln M(Q)-H)
               \le E_P(l-d)\ll d\ln d .
~~~

In particular $D=O(d\ln d)$ initially. Hence $\ln M(A)\ll d^{-1/6}\ln d$, with $A$ initially primitive integral. Since $`\ln M(Q)<\ln2`$ both nonzero endpoint coefficients of $Q$ have modulus one. The bound on $\ln M(A)$ forces $A$ cyclotomic by the [degree estimate](../2026-12-21/the-second-term-in-the-fourth-root-bound.md#the-degree-and-discriminant). The endpoint and dual tests in that construction give (3). Finally, as in its [extra degree estimate (6)](a-stable-recurrence-with-few-extra-roots.md#bounding-the-extra-degree), if $b=\deg A>0$ then

~~~math
       b\ln(l/b)\ll E_A(l)\ll E_Q(l)\le 2E_Q(l-D)\ll d\ln d.
~~~

Since $\ln(l/b)\gg\ln d$, this proves $D=O(d)$. Only the elementary part of the extra degree estimate is needed at this width.

Let $`Y=Y_Q`$ have columns $`v_i`$ given by the remainders of $T^i$ modulo $Q$ in the power basis for $`0\le i<m`$. Set

~~~math
            K=Y[-1/2,1/2]^m,\qquad z=Y\mathbf1/2 .
~~~

The [oblique cube estimate (3)](an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#a-covering-estimate) applies by (3) and $l/m=o(1)$. Consequently for every $j\ge1$,

~~~math
 (jz+0.04jK)\cap\mathbb Z^D
        \ \subseteq\ Y\{0,\ldots,j\}^m
        \ \subseteq\ (jz+jK)\cap\mathbb Z^D .                        \tag{4}
~~~

Indeed any integer point on the left has an integer preimage by the initial basis columns. A real preimage is within $0.02j$ of the constant $j/2$ in every slot. Modifying the integer preimage by a lattice vector in $`T_Q(m)`$ puts it within $1.47$ of this real preimage. Its entries are strictly between $-1$ and $j+1$.

## A volume bound for the finite quotient

Take the [Lewis coordinates](one-metric-for-all-alphabets-and-all-images.md#the-common-metric)

~~~math
 \Omega=\sum_i v_i v_i^{\mathsf T}/w_i,\qquad
 w_i=(v_i^{\mathsf T}\Omega^{-1}v_i)^{1/2},\qquad
 T=\Omega^{-1/2},\quad C_0=TK,\quad h=\tfrac12\ln\det\Omega .
~~~

The positive weights sum to $D$. We need two estimates.

* Every $`w_i\le 2\lambda`$. Indeed $`v_i^{\mathsf T}(YY^{\mathsf T})^{-1}v_i\le2\lambda`$ by the [endpoint projection bound (3)](a-stable-recurrence-with-few-extra-roots.md#the-dual-and-the-endpoint-projections) using $m\ge2l+1$. Thus $`w_i^2\le 2\lambda\max_k w_k`$.
* For a lattice $\Gamma$ of full rank in these coordinates, let $`V_\Gamma`$ denote Euclidean volume modulo $\Gamma$. The [volume and covering bounds (4)–(5)](one-metric-for-all-alphabets-and-all-images.md#the-lattice-minimum-in-this-metric) give

~~~math
 \begin{aligned}
  \ln V_\Gamma(tC_0)&=
      \min_{R\subseteq\Gamma}\{\ln\det R+(D-\mathrm{rank}\,R)\ln t\}
               +O(D),
   \\ \mathbb R^D&=\Gamma+(C_1/\tau(\Gamma^\vee)) C_0 ,
 \end{aligned}                                                       \tag{5}
~~~

where $t>0$, $`C_1`$ is absolute and $\tau$ takes the infimum of the determinant to the reciprocal rank over all nonzero sublattices. The volume argument works at every real scale. Equivalently rescale the lattice and use the statement at one.

Write $`\Gamma_*=T\mathbb Z^D`$. Then $`\tau(\Gamma_*^\vee)\ge(2\lambda)^{-1/2}`$. Indeed a rank-$`r`$ sublattice of its dual has Gram matrix $L\Omega L^{\mathsf T}$ for an integral full row rank $L$. The matrix $LY$ has a nonzero integer minor, so Cauchy–Binet proves the assertion. Fix $\lambda$ so small that $`C_1\sqrt{2\lambda}\le0.001`$, with one further absolute smallness condition below. A measurable fundamental domain of $`\Gamma_*`$ can therefore be chosen inside $`0.001 C_0`$ by translating representatives into this body.

Let $\Gamma$ be the kernel in $`\Gamma_*`$ of evaluation at $\alpha$ followed by reduction modulo $I$, undoing $T$ before evaluation. Thus $\ln\det\Gamma=\ln q-h$. For $0.005\le c\le1$ and any center $v$, count the $\Gamma$-classes hit by $`\Gamma_*\cap(v+cjC_0)`$. This number times $e^{-h}$ is between the volumes modulo $\Gamma$ of $`(c-0.001)jC_0`$ and $`(c+0.001)jC_0`$. Indeed use the fundamental cells at the indicated lattice points, observing that cells differing by $\Gamma$ agree in the quotient. By (4)–(5),

~~~math
 \ln |jB_I| =
   h+\min_{R\subseteq\Gamma}
        \{\ln\det R+(D-\mathrm{rank}\,R)\ln j\}+O(D).                 \tag{6}
~~~

### Passing to a shift-invariant space

Use the rational recurrence space $`V_Q`$ of row combinations of $Y$. For $`U\subseteq V_Q`$ of dimension $r$ write $X=LY$ for a row basis of $U\cap\mathbb Z^m$. Here $L$ is integral by the initial basis columns, and $L\mathbb Z^D=\mathbb Z^r$ by primitivity. Set

~~~math
 h_w(U)=\tfrac12\ln\det(L\Omega L^{\mathsf T}),\qquad
 e(U)=\ln[\mathbb Z^r:L T^{-1}\Gamma],\qquad
 \Psi_t(U)=h_w(U)+tr-e(U).
~~~

The values at $U=0$ are zero. For the kernel lattice $R=\Gamma\cap\ker(LT^{-1})$,

~~~math
               \ln\det R=\ln q-h+h_w(U)-e(U) .                      \tag{7}
~~~

In fact the orthogonal quotient has determinant $`\exp(e(U)-h_w(U))`$, by the volume change of $LT^{-1}$ on its row span. This parametrizes all primitive sublattices of $\Gamma$, as $T^{-1}\Gamma$ has finite index in $\mathbb Z^D$. Saturating can only decrease a trial in (6).

Write $J$ for the forward shift on recurrence rows, using the relation $Q$ at the end. For every $t$,

~~~math
       \Psi_t(JU)\le \Psi_t(U)+c_0,\qquad c_0=(1+\ln2)/2 .           \tag{8}
~~~

Indeed $J$ acts on initial states by a unimodular companion matrix, and the index term is unchanged since $T^{-1}\Gamma$ is invariant under multiplication by the variable and its inverse. This uses that $\alpha$ is a unit and $I$ an ideal. For the metric term apply the [shift estimate (6)–(7)](full-coverage-at-the-scale-of-a-recurrence-projection.md#lewis-coordinates-and-the-cost-of-shifting-a-subspace) to $Y$. Its end-column hypothesis holds at both ends by (3). In a block of $l+1$ sites the orthogonalized end shift of $Q$ has end coefficient of modulus one and squared norm at most $e^{2\lambda}$. Thus the end column is a combination of the others with squared coefficient norm at most $e^{2\lambda}-1\le1$.

Take a minimizer $`U_0`$ of $`\Psi_t`$. Such a minimizer exists by (7) and discreteness of the exterior powers of the lattice. The function is submodular by (7), since saturated kernel lattices satisfy the determinant inequality for sum and intersection, with the two operations reversed on row spaces. Starting from $`U_0`$, form $`U_{i+1}=U_0+JU_i`$. Minimality at $`U_0\cap JU_i`$ and (8) give $`\Psi_t(U_{i+1})\le\Psi_t(U_i)+c_0`$. The increasing sequence stops at an invariant $`V_F`$, the recurrence space of a monic divisor $F\mid Q$, including $F=1$. This follows from the cyclic companion module over the rationals, also for repeated factors. With $r=\deg F$ we have proved

~~~math
              \min_U\Psi_t(U)\ge\Psi_t(V_F)-c_0r .                   \tag{9}
~~~

### The two possibilities for the index

For $F\mid Q$ the integral basis may be taken to be $`Y_F`$, the power remainder matrix modulo $F$. Its map on $Q$-remainders is ordinary reduction modulo $F$.

* If $P\mid F$ then $`e(V_F)=\ln q`$. Indeed evaluation modulo $I$ factors through this reduction. Each distinct algebraic reading needs a different integer reading modulo $F$. Adding the half-unit coordinate cube to the latter points stays in a translate of $`(j+1)Y_F[-1/2,1/2]^m`$ by the first $r$ columns. Hence

~~~math
 S_j\le r\ln(j+1)+\ln\mathrm{vol}_r(Y_F[-1/2,1/2]^m)
                \le h_w(V_F)+r\ln j+O(D).                            \tag{10}
~~~

The last bound follows by projecting $`C_0`$ to the row space of $LT^{-1}$, then applying that map. The projected volume is at most $e^{O(D)}$ by the [radius estimate (3)](one-metric-for-all-alphabets-and-all-images.md#the-common-metric).

* If $P\nmid F$ then $F$ divides $A$. Each cyclotomic order occurring in $A$ is at most $`2D^2<d^3`$, by $\varphi(k)\ge\sqrt{k/2}$. Thus $F(\alpha)$ is a unit modulo $I$. One can correct any representative modulo $F$ by a multiple of $F$ to kill its image in $O/I$, proving $`e(V_F)=0`$. The weight bound and a nonzero integral minor give

~~~math
                 h_w(V_F)\ge(r/2)\ln(1/(2\lambda)).                 \tag{11}
~~~

At $t=\ln j$ equations (6)–(11) prove the first line of (1). Indeed the minimum in (6) after adding $h$ is $`\ln q+\min_U\Psi_{\ln j}(U)`$, and the two alternatives give at least $`S_j-O(D)`$ or $\ln q-O(D)$. The upper bound follows by reduction.

## Every residue above the threshold

Choose an absolute $`c_2>0`$ with $`C_1 e^{-c_2}\le 0.005`$ and impose $`\tfrac12\ln(1/(2\lambda))\ge c_2+c_0`$. Suppose $`S_j\ge\ln q+Cd`$. Apply (9) now at $`t=\ln j-c_2`$. In (10) the surplus $Cd$ absorbs $`(c_2+c_0)r+O(D)`$ by choosing $C$ sufficiently large after fixing $\lambda$. In (11) the bound on $\lambda$ suffices. Thus $`\Psi_t(U)\ge0`$ for every $U$. By the quotient determinant in (7), this says

~~~math
          \tau(\Gamma^\vee)\ge e^{c_2}/j,\qquad
                       \mathbb R^D=\Gamma+0.005j C_0 .               \tag{12}
~~~

Indeed primitive sublattices of the dual are dual to orthogonal quotient lattices, and (5) gives the covering. Every class of $`\Gamma_*/\Gamma`$ has a representative within $`0.005j C_0`$ of $Tjz$, so (4) proves full coverage.

Here are details for the multiplicities in (2). Let $B'$ consist of the algebraic readings of the points of $`\Gamma_*`$ inside $`0.01j C_0`$, with $T$ undone as before. Then

~~~math
             |B'|\ge e^{-O(D)}|jB|,\qquad
                   |2jB|\le e^{O(D)}|jB| .                          \tag{13}
~~~

In fact a translate of $`2j C_0`$ is covered by $e^{O(D)}$ translates of $`0.005j C_0`$, by a maximal packing of half-sized translates. In each occupied translate subtract one of its lattice points. All differences belong to $`0.01j C_0`$, so $`|2jB|\le e^{O(D)}|B'|`$ by (4). Also $B'$ translates into $jB$ by a single lattice point within $`0.001 C_0`$ of $Tjz$, available from the small fundamental domain. This proves (13).

Choose one reading for each occupied residue in $`jB_I`$. Adding each of these to all readings above one fixed residue gives $`|jB_I|N_j(u)`$ distinct readings in $2jB$. The first line of (1) and (13) give the upper bound in (2). Under (12) some class contains at least $`|B'|/q`$ readings of $B'$. To translate this class to any prescribed one, choose a representative for the difference within $`0.005j C_0`$ of $Tjz$ by (12). The translated points all fit in (4), proving the lower bound.

## The first split and full coverage at the same prime

Fix a large bit length $n$. Exclude at most an $O(n^{-2})$ fraction of the $n$-bit primes. At each remaining prime $p$ the following holds simultaneously for **every** source with $d\le n^{2/3}$ and $`0<H\le h_0`$, and every root $x$ modulo $p$. Let $y$ be the lift satisfying $P(y)=0\bmod p^2$. With binary digits let $S(m)$ be the algebraic log count at width $m$, and write

~~~math
   \tau=\min\{m:|A_m(y;p^2)|>|A_m(x;p)|\},\qquad
   f=\min\{m:|A_m(x;p)|=p\}.
~~~

Here $`A_m(v;M)`$ denotes the binary sums of $1,v,\ldots,v^{m-1}$ modulo $M$. There is an absolute $C'$ with

~~~math
 \boxed{\begin{aligned}
      \ln p-C'(d+\ln n)&\le \ln |A_{\tau-1}(x;p)|\le\ln p,
               \\ \tau-1&\le f\le\tau+C'(d+\ln n)/H.
 \end{aligned}}                                                      \tag{14}
~~~

For all $m\le\max(\tau,f)$, the algebraic partition of the binary words is exactly the partition at $y$ modulo $p^2$. In particular (14) concerns ordinary binary counts in two finite cycles.

The roots are automatically simple since the log absolute discriminant is at most $d\ln d+2dH=o(n)$. For this application the order condition in Theorem 1 can also be omitted. It was used only to exclude a cyclotomic order $k$ with $\varphi(k)\le D=O(d)$. If the root order divided such a $k$, the nonzero norm of $\alpha^k-1$ would be divisible by $p$, yet its log absolute value is at most $kH+d\ln 2=o(n)$. Here $k\ll D\ln(2D)$ follows from $k/\varphi(k)\ll\ln(2k)$ by the [elementary prime product bound](ordinary-doubling-at-rotations-of-arbitrary-prescribed-orders.md#sums-of-reduced-residues) and $k\le2D^2$.

### The simultaneous prime exclusion

For each $P$ let $v$ be the last length for which

~~~math
                S(v)\le(n-1)\ln 2-Kd-5\ln n                         \tag{15}
~~~

with $K$ a sufficiently large absolute constant. We have $v\ge d^{4/3}$ by the trivial count and $d\le n^{2/3}$. Also $v\ll n(\ln n)^3$ by $S(v)\ge vH$ from [contracting volume](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) and the degree bound.

By (13) at $j=1$, the number of distinct **differences** of algebraic readings at this width is at most $\exp(S(v)+O(d))$. Indeed binary sums are centrally symmetric, so their difference set is a translate of their double. Each nonzero difference has log absolute norm at most $`vH+d\ln v<2(n-1)\ln2`$ for sufficiently large $n$. It therefore excludes at most one $n$-bit prime. Any collision between distinct readings above a root of $P$ would exclude that prime by divisibility of the norm.

The [count of possible polynomials (3)](../2026-12-17/how-many-multipliers-at-one-prime-have-a-small-ordinary-subset-sumset.md#counting-irreducibles-with-a-varying-measure-cap) is at most $\exp(O(d))$ at each degree. Summing the exclusions using (15), then dividing by the number of primes in the dyad, costs $O(n^{-4})$ for sufficiently large $K$. This is stronger than needed. The length $v$ was chosen independently of the prime. Thus at each retained prime there is no split through $v$, and

~~~math
       \ln |A_{\tau-1}(x;p)|\ge S(v)>
                 (n-1)\ln2-Kd-5\ln n-\ln2 ,
~~~

since one extra bit at most doubles the count.

### Passing the threshold

For clarity, both lengths are finite. Put $l=\lfloor(\ln p)/H\rfloor+1$. There are more than $p$ distinct algebraic readings by width $l$. Throughout this prefix a nonzero algebraic difference has log absolute norm at most $`lH+d\ln l<2\ln p`$, so distinct algebraic readings stay distinct modulo $p^2$ at $y$. Indeed vanishing there puts the difference in an ideal of index $p^2$, whereas the index of its principal ideal in $O$ is its absolute norm. Thus $\tau\le l$.

By [preservation of the earlier count (2)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support),

~~~math
                    S(v+b)\ge S(v)+bH-d\ln64 .
~~~

Taking $b=\lceil C''(d+\ln n)/H\rceil$ for a sufficiently large constant makes the right side at least $\ln p+Cd$. Therefore $f\le v+b$ by (1), and $`v<\tau`$. Up to $\max(l,v+b)$ the same norm estimate remains strictly below $2\ln p$ since $d\ln n=o(n)$. This proves the partition assertion. Finally, if all first residues occur by $f$, equality of the two finite partitions at $f+1$ would give a section $s$ with $s(u+x^f)=s(u)+y^f$ modulo $p^2$ for every $u$. Iterating $p$ times is impossible. Thus $\tau\le f+1$ and (14) follows.

For example, at $\tau-1$ the log count divided by the length is at least $(\ln p-O(d+\ln n))/(\tau-1)$. The remaining uniform growth problem requires an upper bound $\tau=O(n)$ with an absolute constant for the difficult lifts. The transition estimate localizes the two events relative to each other and does not establish that absolute bound.

## Degrees within a logarithmic factor of the bit length

The same argument gives a wider range if we keep the degree $D$ of the auxiliary polynomial in the error. For $m\ge d(\ln d)^4$ put

~~~math
              W(d,m)=d+\frac{d\ln(2d)}{\ln(m/d)} .
~~~

In (1) and (2) one can replace each $Cd$ by $C W(d,m)$ throughout this range. In (14) one can take **every** $d\le n/(2(\ln n)^4)$ simultaneously and replace $d+\ln n$ by $W(d,n)+\ln n$. For $d\le n^{1-\epsilon}$ with fixed $`0<\epsilon<1`$, this is still $`O_\epsilon(d+\ln n)`$.

To check this, in the construction of (3) take

~~~math
       M=\left\lfloor\min\{d^2,m/\ln\ln d\}\right\rfloor .
~~~

We still have $l/m=o(1)$ and $`E_P(2M)\ll d\ln d`$. Initially $D=O(d\ln d)$, so the extra log measure is

~~~math
             \ln M(A)\ll d(\ln d)/M
                 \ll\frac{\ln\ln d}{(\ln d)^3}
                 =o\left(\frac{(\ln\ln d)^3}{(\ln d)^3}\right) .
~~~

The degree bound excludes nontorsion factors as before. Now $\ln(l/b)\gg\min(\ln d,\ln(m/d))$ for $`0<b=D-d\ll d\ln d`$. The same bound on $`E_A(l)`$ gives $D\ll W(d,m)$. All subsequent estimates (3)–(13) use only $O(D)$ losses. In particular $`2D^2<d^3`$ for large $d$.

For the prime assertion the modified right side in (15) is $(n-1)\ln2-K W(d,n)-5\ln n$. This allows at least $\lceil n/2\rceil$ bits. At all lengths $m\ge\lceil n/2\rceil$ we have $m\ge d(\ln d)^4$ and $W(d,m)\ll W(d,n)$. Now $D\ln(2D)=o(n)$ uniformly, so simplicity and the exclusion of the small cyclotomic orders remain automatic. The sum over degrees in the prime exclusion still converges after factoring out $2^n n^{-5}$ because $W(d,n)\ge d$. The same argument gives (14) with the stated loss.

## Consequence stated in finite cyclic groups

There are absolute $C\ge128$ and $K$ for which the following holds. At an $n$-bit prime let $x$ have order greater than $p^{1/3}$. Suppose some nonzero $t\bmod p$ satisfies

~~~math
      \max_{0\le i<\lceil C\ln p\rceil}
                \left\|\frac{t x^i}{p}\right\|\le e^{-\sqrt n}
~~~

with distance to the nearest integer. Use the unique compatible lifts $`y_a`$ preserving all collisions on these initial positions, starting at $`y_1=x`$. They can be found from [one shorter pair of words](one-small-frequency-and-every-next-digit.md#the-remaining-test-on-one-specified-lift). Set $`U_a(m)=\ln|A_m(y_a;p^a)|`$.

At **every** sufficiently large prime, for all $b>a\ge1$ and all lengths $m\ge1$,

~~~math
 \boxed{\begin{aligned}
    0&\le\min\{a\ln p,U_b(m)\}-U_a(m)\le K\sqrt n,
    \\ U_b(m)&\ge a\ln p+K\sqrt n
                    \quad\Longrightarrow\quad |A_m(y_a;p^a)|=p^a .
 \end{aligned}}                                                       \tag{16}
~~~

Thus if even one residue is missed at depth $a$, the gain from **all** later digits together has log size at most $2K\sqrt n$. This includes lengths much longer than the initial test.

For the first strict increase $\tau$ from depth one to depth two and first full coverage $f$ at depth one, put $`L_n=(\ln n/\ln\ln n)^3`$. Then

~~~math
     0\le f+1-\tau\ll\sqrt n\, L_n\ln n,\qquad
     \ln p-U_1(\tau-1)\ll\sqrt n\ln n.                               \tag{17}
~~~

Outside an $O(n^{-2})$ fraction of primes both bounds hold **without the factor $\ln n$**, simultaneously at all passing $x$.

Indeed [extraction (7)](one-small-frequency-and-every-next-digit.md#extracting-a-polynomial-at-the-original-prime) gives a source with $d=O(\sqrt n)$ and $H\le1/C$. Choose $C$ large enough to apply Theorem 1. Its root lifts are the specified lifts by uniqueness. Equation (1) proves (16) for $m\ge d^{4/3}$ because $`U_b(m)\le S(m)`$. At shorter widths every algebraically nonzero difference has log absolute norm at most $mH+d\ln m=o(n)$, so reduction already preserves all distinct values at depth one. The order condition of Theorem 1 holds since $p^{1/3}>d^3$.

For (17), $`1/H\ll L_n`$ by the degree bound and $\tau\le\lfloor(\ln p)/H\rfloor+1$ as above. A difference splitting at $\tau$ has nonzero absolute norm at least $p$, so

~~~math
       \tau H\ge\ln p-d\ln\tau,\qquad
       U_1(\tau-1)=S(\tau-1)\ge(\tau-1)H .
~~~

The equality follows from the norm estimate modulo $p^2$ through that width. At length $\lceil(\ln p+Cd)/H\rceil$ with a sufficiently large constant, contracting volume and (1) give full coverage. This proves (17), and (14) gives the stronger generic assertion.

In particular at these inputs the first split and full coverage are separated by $o(n)$ positions. It remains open to bound either time by a fixed multiple of $n$ independently of the input.
