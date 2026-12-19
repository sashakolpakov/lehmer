# Covering a Cartesian power with one shorter binary word

We use one word of bits to read several different progressions, stopping each coordinate when it reaches the end of the original word. The resulting tuples cover a Cartesian power of the full ordinary set, by taking differences and adding a set of translations. To leading order the log number of translations is at most the cost of joining two halves of one ordinary word. The bound holds for arbitrarily many fixed, pairwise coprime strides in the range below.

## A statement in the prime cycle

Use an [ordinary minimizing pair](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#the-finite-experiment) $(p,x)$ at $n=2^j$. Thus $p$ has bit length $n^2$, the order is at least $n^2$ and the ordinary support size $Y_n(x)$ is minimal under these two conditions. Write

~~~math
   A=\left\{\sum_{a\lt n}\epsilon_a x^a:\epsilon_a\in\{0,1\}\right\},
   \quad S=\ln|A|,\quad Q=\ln\frac{Y_{n/2}(x)^2}{|A|},
   \quad s=S/n,\quad b=1-\frac{\ln Y_{2n}(x)}{2S},
~~~

where all position indices start at zero. For a finite nonempty set $I$ of distinct positive strides, put $l_i=\lceil n/i\rceil$, $m=\max_{i\in I}l_i$ and form the following subset of $A^I$,

~~~math
    W_I=\left\{\left(\sum_{a=0}^{l_i-1}\epsilon_a x^{ia}\right)_{i\in I}:
                                 \epsilon\in\{0,1\}^m\right\}.
~~~

All the coordinates use prefixes of **the same** word. If $I$ consists of primes in $[T,2T]$ for some $T\ge5$, this word has length at most $\lceil n/T\rceil$.

**Theorem.** As $s,b\to0$ at the ordinary minima, for every fixed $I$ of pairwise coprime strides coprime to six,

~~~math
   \boxed{\begin{aligned}
          \ln |W_I|&\ge |I|S-(1+o(1))Q,
          \\ A^I&\subseteq T_I+W_I-W_I,\qquad
             T_I\subseteq A^I,\qquad \ln |T_I|\le(1+o(1))Q .
   \end{aligned}}                                                     \tag{1}
~~~

Thus every target tuple can be represented by one of the translations and **one shared signed word** of length $m$. The same signed coefficient is used at every coordinate still active at that position.

The error can depend on $I$. With unrestricted prime factors, any fixed pairwise coprime list satisfies the result after at most one deletion. More generally for any fixed $I$ with injective lcm in [the joint count theorem](one-bound-for-divisor-and-ratio-losses-in-joint-binary-counts.md#finite-data-and-the-result) one can use $(M(I)+o(1))Q$ in both bounds, where $M(I)$ is the maximum frequency of a nontrivial divisor or of a ratio bigger than one in $I$. This includes all fixed lists of integers coprime to six.

## Extending a list of unequal lengths

The following elementary comparison is useful. Suppose the current tuples have two groups of coordinates, frozen and active. Their projection onto the active coordinates is $C$. Append arbitrary independent new bits whose joint contributions on the active coordinates form a set $B$, leaving the frozen coordinates unchanged. If the number of different old tuples is $N$ and the new number is $N'$, then

~~~math
                   N'\ge N\frac{|C+B|}{|C-C|}.                        \tag{2}
~~~

Indeed in each nonempty fiber of the frozen coordinates let $D\subseteq C$ be the possible active values. Then $|C+B||D|\le |C-D||D+B|$. For each $z\in C+B$ fix $z=c_z+b_z$ and map $(z,d)$ to $(c_z-d,d+b_z)$. The sum recovers $z$, which determines $c_z$ and hence $d$. Use $C-D\subseteq C-C$ and sum over the fibers.

For $J\subseteq I$ nonempty let $C_w(J)$ be the joint set in width $w$ on the coordinates indexed by $J$ with all coordinates using the same $w$ bits. Write $V_w(J)=\ln|C_w(J)|$. At all widths we use with $w\asymp_I n$ and $(w-1)\max J<n$,

~~~math
 \begin{aligned}
      \ln|C_w(J)-C_w(J)|&=V_w(J)+o(X),
      \\ V_{w'}(J)-V_w(J)&=(w'-w)H\sum_{i\in J}i+o(X)
                         \quad(w'\ge w,\ (w'-1)\max J\lt n).
 \end{aligned}                                                       \tag{3}
~~~

Here $H$ is the log measure of the common polynomial at the original width, $X=S-nH$ and $Q=X+o(X)$ in the small-loss regime. The lcm hypothesis ensures all these powers are injective on the nontorsion roots. The second line follows from [the joint excess formula (14)](the-size-of-a-power-fiber-at-arbitrary-exponents.md#computing-the-projected-volume-and-the-joint-excess), since all terms after the linear one are independent of $w$ up to $o(X)$.

For the first line, use the native remainders modulo the product of the powered polynomials for $J$ as in the same proof. Their log support is $V_w(J)+o(X)$, their actual excess is $O_I(X)$ and the degree of their actual gcd is $o(X)$. The [fixed sumset estimate (25)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-coefficient-one-for-all-the-overlaps) applies to this reading by the [joint remainder argument](aggregating-the-conditional-growth-of-powers.md#adding-primes-in-any-order). It only uses the small rate and those excess and degree estimates. Negation of the binary set is a translate of itself. Taking differences and mapping the remainders to the finite tuple therefore gives the upper bound in (3). For the lower bound keep one summand fixed.

## Adding successive intervals of bits

Let $u_1<\cdots<u_t$ be the distinct lengths $l_i$ and $`J_a=\{i\in I:l_i\ge u_a\}`$. Begin with $C_{u_1}(I)$ and continue the bits one interval at a time. On the step from $u_{a-1}$ to $u_a$ the active projection before extension is exactly $C_{u_{a-1}}(J_a)$, even though some other coordinates have been frozen. After extension this projection is $C_{u_a}(J_a)$. Equations (2) and (3) show that the log number of tuples increases by at least

~~~math
             (u_a-u_{a-1})H\sum_{i\in J_a}i-o(X).
~~~

The number of intervals is bounded in terms of $I$. Thus

~~~math
 \begin{aligned}
       \ln |W_I|
           &\ge V_{u_1}(I)+H\sum_{i\in I}(l_i-u_1)i-o(X)
           \\ &=\sum_{i\in I}\ln Y_{l_i}(x^i)-B_{u_1}(I)-o(X)
           \\ &= |I|S-T_{u_1}(I)-o(X),
 \end{aligned}
~~~

where $B_{u_1}(I)$ and $T_{u_1}(I)$ are the joint deficit and total loss from [the simultaneous bound (1)–(2)](one-bound-for-divisor-and-ratio-losses-in-joint-binary-counts.md#finite-data-and-the-result). The second line uses (3) for each singleton. This proves the first assertion in (1).

To prove the covering statement, choose $T_I$ maximal in $A^I$ with disjoint translates of $W_I$. Every other translate by a point of $A^I$ intersects one of them. As $W_I\subseteq A^I$, we have

~~~math
          |T_I|\,|W_I|\le |A+A|^{|I|}.
~~~

Again (25) at the original width gives $\ln|A+A|\le S+o(X)$, proving (1). Notice that taking separate covers of the individual progression sets would allow a different signed word in every coordinate.

## A bound at shorter widths

The proof also works after stopping the original word at any integer $w$ with $c n\le w\le n$ for fixed $c>0$. Take the **same** multiplier, use $l_i=\lceil w/i\rceil$ and let $A_w$ be its width-$`w`$ ordinary set. Then $\ln|A_w|=wH+X+o(X)$ by the singleton formula. Each individual progression loses the same log amount relative to $\ln|A_w|$ as it did relative to $S$, up to $o(X)$, and the common-width joint deficit is also unchanged to that precision. Thus (1) holds with $A_w,\ln|A_w|$ and the new tuple set at $w$, using the same $Q$ on the right. The small doubling bound at $w$ is (3) for the singleton one.

This supplies a cover at a range of earlier widths. The argument needs fixed lists and a positive lower bound on $w/n$. The estimate does not prove a summable bound on $Q/S$ over the widths.

## One word for several different widths

We can also use a single word for a product of sets from **different prime cycles**. At index $j$ use the preceding notation with a subscript $j$, including $n_j=2^j$, $A_j$, $S_j$, $s_j$, $b_j$. Here distinguish the forward loss $F_j=2S_j-\ln Y_{2n_j}(x_j)$ from $Q_j=2\ln Y_{n_j/2}(x_j)-S_j$. Take $1<\rho<2$ and keep the records

~~~math
                   F_j\ge\rho\max_{j_0\le i\lt j}F_i .
~~~

Assume $s_j,b_j\to0$. For any nonempty set $J$ of these records in an interval of fixed length, assign to each $j\in J$ a finite nonempty set $I_j$ of primes greater than three. Take **all** the primes distinct, from a fixed finite set. Define

~~~math
   l_{j,v}=\lceil n_j/v\rceil,\qquad
   \mathcal A=\prod_{j\in J}A_j^{I_j},\qquad
   \mathcal W=\left\{
          \left(\sum_{a\lt l_{j,v}}\epsilon_a x_j^{va}
                     \pmod{p_j}\right)_{j\in J,\,v\in I_j}
              :\epsilon_a\in\{0,1\}\right\}.
~~~

Again there is just one bit at each position $a$. Put $Z=\sum_{j\in J} F_j$. As the left endpoint tends to infinity,

~~~math
   \boxed{\begin{aligned}
          \ln\frac{|\mathcal A|}{|\mathcal W|}&\le(1+o(1))Z,
          \\ \mathcal A&\subseteq T+\mathcal W-\mathcal W,\qquad
              T\subseteq\mathcal A,\qquad \ln|T|\le(1+o(1))Z .
   \end{aligned}}                                                       \tag{4}
~~~

In particular $Z\le \rho F_{\max J}/(\rho-1)$ regardless of the number of records. The hypothesis on $b_j$ here concerns the different-width statement.

### Proof

At a common prefix of length $u$ comparable to the largest $n_j$, fitting every progression under consideration, the joint deficit from the sum of the separate log counts equals the sum of **all pair deficits**, up to $o(Z)$. A pair deficit is the sum of its two single log counts minus its joint log count. Also (3) applies to every nonempty active sublist, with $H\sum i$ replaced by the sum of $vH_j$ over the active pairs $(j,v)$ and error $o(Z)$.

For details use [the mixed-width argument (5)–(6)](support-along-several-progressions-at-earlier-widths.md#the-joint-deficit-is-an-angular-scalar-product), now taking a fixed number of factors. Its powered polynomials $G_{j,v}$ are pairwise coprime. Their product has degree $o(Z)$, log measure $o(1)$ and excess $O(Z)$ by the signed combination bound. All ordinary minima in the selected interval dominate $Z$ by a factor tending to infinity. Thus the quotient between the actual gcd of the product remainder reading and the product is cyclotomic, by the same minimality comparison. The argument removing this quotient requires arbitrarily many fixed primes where powering each factor preserves degree and all outputs are mutually coprime with excess bounded by an absolute multiple of that factor's $X_j$ at its original width. Here all exponents are made of primes above three, so any fixed list of such extra primes larger than the assigned strides works by fixed-exponent injectivity and the mixed-width separation. Apply the signed combination bound to their products, with the number of assigned strides fixed. The bound for projected fibers and the sumset estimate used in (3) now hold for this product, with error $o(Z)$. The higher-threshold comparison loses at most $o(Z)$ in the log number of remainders since this loss adds over the fixed list. Radial costs add to within $o(Z)$ as the degree is $o(Z)$, and the angular term is quadratic in the sum of the vectors. Its cross terms are exactly the negative pair deficits to this precision. This proves both assertions about the active sublists.

Apply (2) at the successive lengths as before. Up to $o(Z)$ the total loss is bounded by the sum of the log losses on the individual progressions and all the pair deficits at the shortest length. Use [the record inequality (1)](support-along-several-progressions-at-earlier-widths.md#bounds-at-records) with weights one, with the stride bound large enough for the chosen primes. In its notation, with its forward loss written $F_j$ here, the cross-record pair deficits sum to at most $\sum B_j+o(Z)$ since all ratios for each pair of records are distinct. At each record $j$ write $R_j$ for its assigned progression losses plus the within-record pair deficits. Then

~~~math
                 R_j\le D_j+C_j+o(Z),\qquad R_j\le F_j+o(Z).
~~~

The first inequality uses distinct ratios. The second uses the one-width theorem, the pair expansion at the common prefix and $Q_j=(1+o(1))F_j$ by [the consecutive excess estimates (3)](the-same-excess-at-the-previous-width-and-the-cost-of-changing-minimizers.md). Since $B_j\le(F_j-D_j-C_j)_+$ we have $R_j+B_j\le F_j+o(Z)$. Summation proves the first line of (4). The maximal translation argument in the product group proves its second line since each $A_j$ has log doubling cost $o(F_j)$.

### Making the translation cost arbitrarily small

Fix a positive integer $k$, a target fraction $\theta>0$ and a tolerance $\epsilon>0$. In every sufficiently late such interval one can read $k$ full sets per record with a common word of length at most $\theta\min_{j\in J}n_j$ and with

~~~math
               \ln|T|\le\epsilon Z .
~~~

Indeed choose an integer $r>2/\epsilon$ and allocate $r$ batches of $k$ distinct primes per record, with no repetitions anywhere. Take them so large that the longest required word has the stated bound, possible since the ratio of widths is bounded. In (4) for all batches together the tuple set projects into the product of the individual batch sets. Thus the nonnegative log deficits of those batches sum to at most $(1+o(1))Z$. For one batch this is at most $(1+o(1))Z/r$. The final covering argument for that batch costs a further $o(Z)$.

In particular, by taking the parameters to their limits sufficiently slowly, along any such sequence of intervals there exist covers with $k\to\infty$, common word length $o(\min_{j\in J}n_j)$ and log translation count $o(F_{\max J})$. This last diagonal statement gives no explicit speed. The remaining difficulty is to bound how often such efficient representations can occur.

## An explicit growing number of coordinates

For a single ordinary minimizing pair this last construction admits an explicit rate and works at a continuum of relative widths. Assume $s,b$ positive and tending to zero. Put

~~~math
  L=\min\{\ln(1/s),1/b\},\qquad K=L^{1/10000},\qquad
                k=\left\lfloor(\ln K/4)^{1/3}\right\rfloor .
~~~

For all sufficiently large $L$ one can choose **the same** $k$ distinct primes in $[e^k,4e^k]$ such that, simultaneously at every integer $n/K\le w\le n$,

~~~math
 \boxed{\begin{gathered}
   \ln|W_I(w)|\ge k\ln|A_w|-O(Q/k),
   \\ A_w^I\subseteq T_I(w)+W_I(w)-W_I(w),\qquad
                   \ln|T_I(w)|\ll Q/k .
 \end{gathered}}                                                      \tag{5}
~~~

Here $W_I(w)$ uses lengths $\lceil w/i\rceil$. Thus each tuple is represented with one shared signed word of length at most $\lceil w e^{-k}\rceil$ after a translation. The translations may depend on $w$. The stride selection requires only the original finite prime cycle.

### Uniform extension cost

Use the [growing-list formula (9)](controlling-the-joint-excess-on-growing-lists.md#uniform-joint-count-formula) for every nonempty $J\subseteq[1,K]$ with all members coprime to six. Each of these exponents is injective by Theorem 2 there. Throughout its width range $n/K^2\le u\le n$, $(u-1)\max J<n$, that formula gives

~~~math
                 V_u(J)=uH\sum_{i\in J}i+R(J)+O(Q/K^{40}),              \tag{6}
~~~

with $R(J)$ independent of $u$ and $`R(\{1\})=X+O(Q/K^{40})`$. We also have

~~~math
              \ln|C_u(J)-C_u(J)|\le V_u(J)+O(Q/K^{39}).               \tag{7}
~~~

To check (7), use [the same projection and transfer bounds](controlling-the-joint-excess-on-growing-lists.md#projection-and-transfer) for the joint polynomial remainders. In the notation there the log count differs from $D_u^{F'}+\ln V_u^{F'}$ by $O(KX/\Lambda^{1/4})$ with $\Lambda=\ln(1/s)$. Transfer to the tuple loses at most $O(KX/\Lambda)$. The cell upper bound for signed digits instead of bits dilates the projected body by three relative to the original unit cube, costing at most $d_{F'}\ln3$ in the log of the projected volume, just as in [the fixed sumset bound (25)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-coefficient-one-for-all-the-overlaps). Use the unquotiented body for this upper bound. Before dilation the log difference between its volume and the volume modulo the projected lattice is $O(X/K^{44}+KX/\Lambda)$ by the projected Gaussian estimate there. Since $d_{F'}\ll KX/\Lambda$, $Q\sim X$ and $\Lambda\ge K^{10000}$, these errors give (7).

Now let $I$ consist of at most $K$ distinct primes in $[5,K]$ and put $u_0=\lceil n/\max I\rceil$. Define $D(I), B_{u_0}(I)$ at the original width as in the growing-list formula. Applying (2) with (6)–(7) at the successive lengths $\lceil w/i\rceil$ yields

~~~math
       |I|\ln|A_w|-\ln|W_I(w)|
                 \le D(I)+B_{u_0}(I)+O(Q/K^{35}).                    \tag{8}
~~~

Indeed all active lengths are at least $n/K^2$ and fit the width constraint. At most $K$ extensions are made. By (6) the joint deficit for the initial common prefix differs from $B_{u_0}(I)$ by $O(KQ/K^{40})$, and each individual loss relative to $A_w$ differs from the one at $n$ by $O(Q/K^{40}+KH)$ from rounding. The term $K^2H$ is negligible since $H\le s$ and $X\gg\Lambda$. The covering cost satisfies the same upper bound by (7) for the singleton one and the maximal translation argument.

### Selection without a search over widths

Take $k^2$ distinct primes in $[e^k,4e^k]$ by the [elementary prime estimates](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides). For their set $P_0$,

~~~math
             2\ln\prod_{i\in P_0}i\le2k^2(k+\ln4)\le\ln K .
~~~

Use [the growing-list inequality (1)](controlling-the-joint-excess-on-growing-lists.md#finite-counts-and-range) with $t=2$ at the common width $u=\lceil n/\max P_0\rceil$. It gives $D(P_0)+B_u(P_0)\le4Q+O(Q/K^{20})$. Partition the primes arbitrarily into $k$ batches of $k$. The separate $D$ terms add exactly. The sum of the $B_u$ terms is at most $B_u(P_0)$ since the joint tuple set embeds into the product of the batch tuple sets. Choose a batch minimizing the sum of its two losses. This gives $D(I)+B_u(I)\le (4+O(K^{-20}))Q/k$. Replacing $u$ by $u_0$ costs $O(KQ/K^{40})$ by (6). Equation (8) proves (5) at every stated width with the same batch.

### Independent stopping widths and residue classes

The same $I$ works if each coordinate has its own integer width $n/K\le w_i\le n$ and its own residue $0\le r_i<i$. Put $\mathcal A=\prod_{i\in I}A_{w_i}$, $l_i=\lceil(w_i-r_i)/i\rceil$ and

~~~math
      \mathcal W=\left\{\left(x^{r_i}\sum_{a\lt l_i}\epsilon_a x^{ia}\right)_{i\in I}
                      :\epsilon\in\{0,1\}^{\max_i l_i}\right\}.
~~~

Then

~~~math
   \ln|\mathcal A|-\ln|\mathcal W|\le (4+o(1))Q/k,\qquad
   \mathcal A\subseteq T+\mathcal W-\mathcal W,\qquad
                     \ln|T|\le (4+o(1))Q/k .
~~~

To see this, sort the new $l_i$ in increasing order. At the initial length $\min_i l_i$ and at every extension, each active $i$ satisfies $(u-1)i<w_i\le n$ at both endpoints $u$ and $u\ge n/K^2$, since $i\le4e^k=o(K)$. The factors $x^{r_i}$ are coordinatewise bijections preserving sums. Thus (6) and (7) apply in the new order. The initial joint deficit still differs from $B_{u_0}(I)$ by $O(KQ/K^{40})$. Since $|w_i-il_i|\le i$, the loss $\ln|A_{w_i}|-\ln Y_{l_i}(x^i)$ differs from the original loss at $n$ by $O(Q/K^{40}+KH)$ independently of $w_i,r_i$. This proves (8) with the new log counts. For the cover apply (7) to each $A_{w_i}$ separately. The batch is chosen before any widths or residues are specified. The translations may depend on those choices.
