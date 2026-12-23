# The shift of an overlap at every short scale

## The gain and its error

Take any winner for the minimum number of distinct binary sums on the first $n$ powers of a multiplier $x$ of order at least $n^3$ at a prime of $n^3$ bits. Let $r(n)$ be the minimum log count per site. Put

~~~math
 \begin{aligned}
    A_v&=\sum_{i=0}^{v-1}\{0,x^i\},\quad S_v=\ln |A_v|,\quad
    A=A_n,\quad S=S_n,\quad s=r(n)=S/n,\quad \ell=\ln(1/s),
    \\ D&=x^{-n}(A-A)\cap(A-A),\quad b=\ln|D|,\quad
    Z=2S-S_{2n},\quad \lambda=(S-b)/n.
 \end{aligned}
~~~

Include zero in the overlap. For a nonempty set $B$ define $`g_B(y)=\ln(|B+yB|/|B|)`$ and $`U_B(y)=\max_z|B\cap(z+yB)|`$.

**Theorem.** There are absolute $c,\eta>0$ such that for $n$ sufficiently large, $s$ sufficiently small and $r(8n)>(1-c)s$, uniformly for integers $0\le h\le n$,

~~~math
 \boxed{\displaystyle
 g_D(x^h)=\ln\frac{|D|}{U_D(x^h)}+O(s^\eta b)
         =\min(h\lambda,b)+O\left(\frac{hb}{n\ell}+s^\eta b\right).}   \tag{1}
~~~

The same estimate for $A$ with $h\lambda$ in place of the minimum follows from the [short increment bound (7)](localizing-the-gap-cost-for-short-delays.md#the-two-line-counts). The error in (1) is $o(hb/n)$ whenever $s\to0$ and $h/n\gg s^\beta$ for fixed $`0<\beta<\eta`$. This is smaller than the scale of the difference $hs-h\lambda$, even when $b/S$ tends to zero. The previous [localization by disjoint deletions](localizing-the-gap-cost-for-short-delays.md) controls the error relative to $hs$.

The proof repeats a relation on four ordinary words along paths of arbitrary length. Taking a shifted difference at every step separates the cost of the whole path into a contribution from its starting pair and a contribution from each new pair. We also treat [intersections of several shifted overlaps](#several-overlap-layers).

## A height on windows of sequences

Work with the [algebraic lift of the winner](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial), of minimal polynomial $P$ and unit $\alpha$. The [signed norm test](two-products-of-adjacent-block-overlaps-and-the-abel-sum.md#growth-of-each-factor-under-addition) identifies all the binary partitions in use with those before reduction. The definitions of $D$ and the equalities in $D+x^hD$ also lift, since after clearing negative powers these are tests of length at most $4n$ with coefficients bounded by four. The arbitrarily long paths below concern rational spaces only.

Let $`F_v`$ be the monic gcd of the [weighted optimizer](a-submodular-formula-for-all-alphabets.md#one-chain-of-polynomial-divisors) at price $\ln\sqrt2$ in the scalar kernel at $\alpha$ at width $v$. Write $`F=F_n`$, $`H_R=\ln M(R)`$ for log Mahler measure of a polynomial $R$, $`H=H_F`$ and $k$ for the codimension of the greatest-rank ordinary optimizer at $n$ at the same price. By the [rank and overlap estimates (3)](every-dilate-of-the-two-block-overlap.md#four-words-and-their-common-cost) and the [slope comparison (6)–(7)](a-sharp-cutoff-for-zero-paths-and-greedy-codes.md#separating-the-two-counts), for an absolute $\eta>0$ which we may decrease,

~~~math
 \begin{aligned}
        \deg F\le k&\ll s^\eta b,\qquad Z=b+O(s^\eta b),
       \qquad \ln|jD|\le b+O(s^\eta b\ln(2j))\quad(j\ge1),
        \\ S-nH&=b+O(b/\ell),\qquad
        H_{F_v}=H\quad(n\le v\le4n).
 \end{aligned}                                                        \tag{2}
~~~

Also $H\le s$ and $b\le 3cS$ for sufficiently small $s$, by $Z\le 2n(s-r(2n))$. We will choose $c$ small enough throughout. Write $`F_*`$ for the product of the nontorsion irreducible factors of $F$, with multiplicities.

For a monic divisor $R$ of $F$ let $`V_R`$ be the real space of sequences of length $m$ satisfying recurrence $R$ and use $T$ for the forward shift on their bi-infinite extensions. The first $\deg R$ entries are free initial values. All these integer polynomials have unit constant terms, so all integral windows extend integrally in both directions. Here and below $n\le m\le n+10k$.

For a rational row space $U$ use $\mathcal H(U)$ for its [log absolute minor height](heights-under-iteration-of-a-linear-relation.md#the-expansion-and-the-middle-space), equivalently the log volume of the image of the centered unit cube under evaluation on any basis of the lattice of integer rows in $U$. For shift-invariant $`U\subseteq V_F^a`$ let $H(U)$ be the log Mahler measure of the characteristic polynomial of simultaneous shift on $U$. The latter quantity adds over invariant kernels and images. It is at most $aH$. We use $T$ also for simultaneous shift.

Let $U^+$ be the extension of the rows of $U$ from length $m$ to $m+h$ on all $a$ channels, where $0\le h\le n$. We claim

~~~math
 \mathcal H(U^+)\le\mathcal H(U)+h H(U)
               +O\left(a\left(\frac{hb}{n\ell}+s^\eta b\right)\right). \tag{3}
~~~

For $`V_F`$ alone, the height at width $v$ equals $`\ln Z_F(v)`$, where $`Z_F(v)`$ denotes the volume of the remainder zonotope modulo $F$ in the power basis. The [volume increment (4) and excess estimate (6)](the-volume-of-the-projected-cube-from-the-radial-lengths.md#changing-the-length) give

~~~math
     \ln Z_F(m+h)-\ln Z_F(m)
                      \le hH+O\left(\frac{hb}{n\ell}+s^\eta b\right).
~~~

Indeed the excess is $O(b)$ by monotonicity and concavity from the estimate at $n$. Also $\ln(m/k)\gg\ell$ and $k\ln(2+b/k)\ll s^\eta b$ on decreasing $\eta$.

For the full space $`V=V_F^a`$ this gives the bound multiplied by $a$. Use an integer basis of $V$ starting with one of $U$, possible by saturation, and extend that same basis at the larger width. In the dual of $V$ consider the evaluated cube bodies $`K_m,K_{m+h}`$ and project onto the dual of $U$ by restriction. Each log volume splits into the log volume of its projection and that of its central section up to $O(ak)$. Indeed all fibers are covered by translates of twice the central section, and over half the projected body each fiber contains a translate of half the central section.

As $`K_{m+h}`$ contains both $`K_m`$ and $`(T^*)^hK_m`$ by the two windows, its central section contains half the sum of the old section and its shifted copy. On the annihilator of $U$ the log measure of $`T^*`$ is $aH-H(U)$ by duality. By [expansion inside the slices (4)](volume-growth-in-a-pair-of-projections.md#expansion-inside-the-slices) the central log volume increases by at least $h(aH-H(U))-O(ak)$. Subtracting this from the full increment proves (3).

## The relation on two pairs

Fix $q=n+8k$ and $0\le h\le n$. For four independent words of a common length $v$ let $a,b',c',d'$ be their readings at $\alpha$. Use the output

~~~math
            (a+\alpha^q b',\ c'+\alpha^q d',\ b'+\alpha^h d').
~~~

Consider the greatest-rank weighted optimizers in the joint kernel and in the pair kernel for the last reading alone. Take $m\in[n+k,q]$ where both codimensions equal their respective next ones. These codimensions are nonincreasing from at most $4k,2k$ respectively by [the endpoint ranks and translated inclusions](the-two-projections-of-a-pair-recurrence.md#finding-a-consecutive-equality), so there is such a step. As in that proof, the two orthogonal complements at $m$ are rational and shift invariant in $`V_F^4,V_F^2`$ respectively. Denote them by $W,U$. In $W$ group the four channels as two consecutive pairs.

We recall two facts from the [four-word comparison (4)–(6)](every-dilate-of-the-two-block-overlap.md#four-words-and-their-common-cost). With $`B=F_{m+q}`$ and $`G_B=\{(v,T^qv):v\in V_B\}`$,

~~~math
        \ln|D+x^hD|\ge\mathcal H(W)-2S_{n+q}-O(s^\eta b),
                    \qquad G_B\oplus G_B\subseteq W.                   \tag{4}
~~~

Changing $q$ from $n+4k$ to $n+8k$ changes only absolute constants. Indeed the first two outputs at width $n$ cost at most $`2S_{n+q}`$, and the third output differences over them lie in $D'+x^hD'$ for $`D'=\alpha^{-q}(A_q-A_q)\cap(A-A)`$. The covering cost of replacing $D'$ by $D$ is $O(s^\eta b)$ by the same triangle inequality. The weighted log count comparison at $n$ and padding to $m$ cost $O(s^\eta b)$. The inclusion follows by padding each pair into disjoint intervals of length $m$ in width $m+q$. By nesting, the two combined polynomials are divisible by $B$. In particular $`F_*\mid B`$ by (2).

We also have

~~~math
       \{((0,v),(0,T^h v)):v\in V_{F_*}\}\ \subseteq W.               \tag{5}
~~~

To prove this, first observe that each row identifying the two copies of a shared position in the last reading belongs to its weighted optimizer. Its norm is $\sqrt2$, so adjoining it cannot raise the ordinary log determinant plus codimension price. In the dependent case the lattice index can only improve. The weighted correction is [nonincreasing under inclusion by (3)](a-submodular-formula-for-all-alphabets.md#a-weighted-determinant). Thus the greatest-rank rule and saturation give the assertion. As $m-h\ge k$, the equalities on these positions force the second channel of $U$ to equal $T^h$ applied to the first by the recurrence $F$. Hence

~~~math
                   U=\{(v,T^h v):v\in V_C\}
~~~

for a monic $P\mid C\mid F$, by the [invariant space argument](the-two-projections-of-a-pair-recurrence.md#the-invariant-spaces). Here $P\mid C$ because the true graph on $`V_P`$ is present.

We claim $`H_C=H`$. The ordinary row lattice orthogonal to the graph over $`V_F`$, taking all integer points, is a trial in the last pair kernel since $P\mid F$. Its log absolute minor sum is at most $`\ln Z_F(m+h)+O(k)`$ since the two overlapping windows duplicate each column at most twice. The integer basis of this graph is given by extending integral initial values of $`V_F`$. For $U$ the same description gives log absolute minor sum at least $`\ln Z_C(m+h)`$ because every column is present at least once. Comparing weighted costs, which differ from the corresponding log absolute minor sums by $O(k)$ at either trial, gives

~~~math
       \ln Z_C(m+h)\le \ln Z_F(m+h)+O(k)
                     \le S+(m+h-n)H+O(b/\ell).
~~~

The last step uses the volume estimate at $F$ in (3), with at most two increments, and $`\ln Z_F(n)=S+O(s^\eta b)`$ by the [weighted comparison at a minimum](the-volume-of-the-projected-cube-from-the-radial-lengths.md#passing-through-the-quotient-at-a-minimum).

Write $Q=F/C$ and $`E_R(v)`$ for the excess of the first $v$ shifts of $R$, namely log covolume minus $`vH_R`$. The preceding bound gives

~~~math
       E_C(n)\ll b+nH_Q ,
~~~

since log volume dominates log shift covolume at $m+h$ by complementary minors, and $m+h-\deg C\ge n$. Apply the same [volume increment (4)](the-volume-of-the-projected-cube-from-the-radial-lengths.md#changing-the-length) at $C$ in at most three steps from $m+h$ to $8n$. The excess stays $O(S)$ by concavity, and the total error is $o(S)$ since $\deg C\le k\ll s^\eta S$. Reading at $P$ through the remainder at $C$ gives the upper bound

~~~math
    8n r(8n)\le \ln Z_C(8n)+O(k)
          \le 8S-(8n-m-h)H_Q+o(S).
~~~

Thus $`nH_Q\ll cS+o(S)`$. The [quotient comparison (12)](the-volume-of-the-projected-cube-from-the-radial-lengths.md#disappearance-forces-a-fixed-drop-in-two-doublings) yields $`E_Q(n)\ll b+nH_Q`$ from the bounds for $F,C$. If $Q$ had a nontorsion root, it would be a trial at the original length and the [recurrence volume bound](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) would give $`S\le nH_Q+O(E_Q(n)+k)\ll cS+o(S)`$. This is impossible for sufficiently small absolute $c$. Hence $`F_*\mid C`$. Finally enlarging the joint kernel to require only the last reading embeds its optimizer in the optimizer for the free first and third channels together with the last pair kernel. This is weighted submodularity and the direct sum rule as in (4). Taking orthogonal complements proves (5).

## One difference at each step of a long path

We use two elementary height inequalities. For a coordinate projection of a rational row space, the heights of its kernel and image sum to at most the original height, by [factorization of the minors (2)](heights-under-iteration-of-a-linear-relation.md#heights-of-images-and-kernels). For a rational space of dimension $t$ its cube evaluation distinguishes at most $\exp(\mathcal H+t\ln2)$ binary outputs by the [integer cell argument before (5)](every-dilate-of-the-two-block-overlap.md#four-words-and-their-common-cost).

Take any integer $r\ge2$ and the rational shift-invariant space of paths

~~~math
       W_r=\{(z_0,\ldots,z_{r-1})\in (V_F^2)^r:
                  (z_i,z_{i+1})\in W\text{ for }0\le i\lt r-1\}.
~~~

We have

~~~math
         \mathcal H(W_r)\le(r-1)\mathcal H(W)-(r-2)2S+O(rk).           \tag{6}
~~~

Indeed both projections of $W$ contain $`V_{F_*}^2`$ by (4)–(5), and so each distinguishes at least $\exp(2S)$ binary outputs since $`P\mid F_*`$. To append a step impose agreement of the last pair of the old path with the first pair of a fresh $W$. The map taking their difference has image containing $`V_{F_*}^2`$ and hence of height at least $2S-O(k)$. The cost of imposing the agreement is therefore at most $-2S+O(k)$ relative to the direct sum of the two heights. More explicitly append the difference as an extra block using the graph map on integer rows. In evaluating the graph on a cube, only the coordinates of the two matched pairs require enlargement, by a factor at most two. The log volume increase is $O(k)$, **independent of the path length**, since the rank of their combined projection is at most $4k$. Indeed in the absolute minor sum at most $4k$ columns from those coordinates can occur in any nonzero term. Project onto the appended difference and then drop one copy of the matched pair in the kernel. The coordinate projection inequality gives the claim. Iteration proves (6).

Apply the map

~~~math
       \Delta(z)_i=z_{i+1}-T^h z_i,\qquad 0\le i\lt r-1
~~~

on $`W_r`$. Write $J=\ker\Delta$ there and $`V=\Delta W_r`$. The map is integral and commutes with simultaneous shift. With $`\epsilon_h=hb/(n\ell)+s^\eta b`$,

~~~math
    \mathcal H(J)+\mathcal H(V)
           \le\mathcal H(W_r)+hH(W_r)+O(r\epsilon_h).                  \tag{7}
~~~

In fact the graph of $\Delta$ over $`W_r`$ has an integer basis obtained from the original basis by appending its images. In the dual evaluation on cubes, each original window now contributes on positions from zero through $m+h-1$, with at most three copies of each position, allowing signs. Thus the graph height is at most $`\mathcal H(W_r^+)+O(rk)`$ by enlarging the extended cubes by a factor of three. Use (3) with $a=2r$ and project onto the appended blocks to get (7).

The seed pair of a path in $J$ determines it, and its space of possibilities $`J_0`$ contains $`V_{F_*}^2`$. In fact for $`v,w\in V_{F_*}`$ the path $`z_i=(T^{ih}v,T^{ih}w)`$ is allowed. Decompose each pair as an element of $`G_B`$ and $(0,T^{ih}(w-T^qv))$ and use (4)–(5). Therefore

~~~math
              H(J)=H(J_0)=2H,\qquad
              \mathcal H(J)\ge 2(r-1)hH.                             \tag{8}
~~~

For the second inequality, integral seeds extend integrally, so choose the seed lattice basis and extend along the path. The body evaluated on all the windows contains the sum of the seed body and its image by the dual shift to power $(r-1)h$ using just the first and last windows. The expansion bound used for (3) gives (8) since $`\mathcal H(J_0)\ge0`$.

The image $V$ contains $`G_B^{r-1}`$. Indeed any differences from $`G_B`$ can be realized starting with zero by solving forward in $`G_B`$, using (4). Project successively to the first remaining pair, each time continuing on the kernel with the zero pair removed. Let $`V_i`$, $1\le i\le r-1$, be the successive images. They are rational shift invariant and each contains $`G_B`$. Then

~~~math
        \mathcal H(V)\ge\sum_i\mathcal H(V_i),\qquad
        H(V)=\sum_i H(V_i),\qquad H\le H(V_i)\le2H.
~~~

Every $`V_i`$ has height at least $`S_{n+q}-O(k)`$ since the two windows at $0,q$ leave a gap of at most $8k$ sites and $`G_B`$ distinguishes their readings at $\alpha$. If $`H(V_i)>H`$, its kernel under projection to the first channel has positive log measure because that projection lies in $`V_F`$. This kernel is a scalar recurrence space for a divisor of $F$ with a nontorsion root. At that root the first $n$ positions give at least $\exp S$ distinct binary readings by minimality. The first projection also distinguishes at least this many by $P\mid B$. Thus $`\mathcal H(V_i)\ge 2S-O(k)`$ in this case. Writing $e$ for the number of these indices gives

~~~math
 \begin{aligned}
       \mathcal H(V)&\ge (r-1)S_{n+q}+e b-O(r s^\eta b),
       \\ H(W_r)&=H(J)+H(V)\le(r+1+e)H .
 \end{aligned}                                                        \tag{9}
~~~

Here $`2S-S_{n+q}=b+O(s^\eta b)`$ by (2) and $q-n=8k$.

Combine (6)–(9) to obtain

~~~math
     (r-1)\mathcal H(W)
       \ge (r-2)2S+(r-1)S_{n+q}
           +(r-3)hH+e(b-hH)-O(r\epsilon_h).
~~~

Use $0\le e\le r-1$, divide by $r-1$ and take $r\to\infty$ with the winning input and delay fixed. This proves

~~~math
       \mathcal H(W)\ge 2S+S_{n+q}+\min(hH,b)-O(\epsilon_h).
~~~

By (4) and (2) this gives the desired lower bound for $`g_D(x^h)`$.

For the upper bound use $2b$ for the log count and the [two-window injection at the end of the short-delay comparison](localizing-the-gap-cost-for-short-delays.md#the-two-line-counts), which holds for every $0\le h\le n$. It gives

~~~math
       \ln|D+x^hD|\le 2\ln|5A_{n+h}|-S_{2n+h}
            \le b+hH+O(\epsilon_h)
~~~

by the ordinary alphabet estimate and the short increment bound at both $n,2n$. By central symmetry $`U_D(x^h)`$ is the largest addition fiber. It lies between $`|D|^2/|D+x^hD|`$ and $`|2D|^2/|D+x^hD|`$ by averaging and adding the pairs in that fiber to representatives of the outputs. Finally $H=\lambda+O(b/(n\ell))$, proving (1).

## Several overlap layers

Let $I$ be any nonempty finite set of integer shifts, let $L=\max I-\min I$ and put

~~~math
           D_I=\bigcap_{i\in I}x^iD,\qquad b_L=(b-L\lambda)_+ .
~~~

For $h\ge0$ with $L+h\le n$, put $`\delta=\epsilon_{L+h}=s^\eta b+(L+h)b/(n\ell)`$, decreasing $\eta$ if necessary. Then

~~~math
 \boxed{\begin{aligned}
      \ln|D_I| &= b_L+O(\delta),
      \\ \ln|D_I+x^hD_I| &= b_L+\min(h\lambda,b_L)+O(\delta),
      \\ \ln U_{D_I}(x^h)&=b_{L+h}+O(\delta).
 \end{aligned}}                                                       \tag{10}
~~~

There is **no error per intermediate shift**. In particular this includes every successive operation $B\mapsto B\cap x^tB$ starting from $D$ when the sum of the absolute delays is at most $n$. The resulting $I$ consists of their subset sums.

### The increment on the left

We first prove the comparison

~~~math
      S_{n-L}=S-LH+O(\epsilon_L)\qquad(0\le L\le n/2).
~~~

Write $m'=n-L$, and let $`G_v,k_v`$ be the ordinary optimizer gcd and codimension at $v$ for the same unit. Throughout $n/3\le v\le n$, the [backward assertion (11)](the-volume-of-the-projected-cube-from-the-radial-lengths.md#disappearance-forces-a-fixed-drop-in-two-doublings) applies, since $S-nH\ll b\le 3cS$ and $c$ can be chosen sufficiently small. Thus $`H_{G_v}=H_{F_v}=H`$. As in the [shorter-width estimates (5)](localizing-the-gap-cost-for-short-delays.md#a-longer-deletion-at-the-same-input),

~~~math
        X_v=S_v-vH\ll b,\qquad
        k_v\ell+E_{G_v}(v)+E_{F_v}(v)\ll b .
~~~

Indeed the upper count follows from the trial at $F$, and $`S_v/v\le 3s`$ permits the same native rank and volume comparisons. Passing from $`v-\deg G_v`$ or $`v-\deg F_v`$ shifts to $v$ in these excess bounds uses concavity. The upper bound $`S_{m'}\le S-LH+O(s^\eta b)`$ follows by using the remainder volume at $F$ at $m'$ and the lower side of the [increment estimate (4)](the-volume-of-the-projected-cube-from-the-radial-lengths.md#changing-the-length) up to $n$.

Fix a small absolute $\theta>0$. If $b\le s^\theta S$, the [prefix rank estimate (1)](prefix-rank-at-an-ordinary-minimum.md#one-bound-for-every-longer-prefix-of-the-same-word) at width $\lceil n/2\rceil$ gives $`k_{m'}\ll s^{\eta_0} b`$ for some $`\eta_0>0`$. Indeed its excess at $n$ is $S-nH\ll b$, and the parameter in that bound is at least a constant times $s^{-\theta}$, taking $`\theta<1`$. Hence $`\ln Z_{F_{m'}}(m')=S_{m'}+O(s^\eta b)`$ by the [weighted comparison (6), (8)](a-submodular-formula-for-all-alphabets.md#all-shifts-of-the-gcd-at-the-original-width). Apply the upper volume increment bound at $`F_{m'}`$ up to width $n$, with degree at most $`k_{m'}`$ and excess $O(b)$. Since $`S\le\ln Z_{F_{m'}}(n)+O(k_{m'})`$, this proves the lower bound in this case.

Now suppose $b>s^\theta S$. For a monic unit polynomial $R$ put $`f_R(t)=tH_R+E_R(t)`$, its log shift covolume. Choose $\theta$ smaller than half the exponent in the [comparison of global minima (4)](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#comparing-two-global-minima). That comparison gives

~~~math
               f_R(n)\ge S-O(s^\eta b)
~~~

for every such $R$ of degree at most $n$ having a nontorsion root. Write $B(v)$ for the ordinary minimum at price $u=\ln\sqrt2$. By the [growing penalty estimate (1)](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#a-bound-for-one-recurrence), $`B(m')\le S_{m'}+O(s^{1/20} b)`$.

Take the last $`i<m'`$ with equal ordinary codimensions at $i,i+1$. Such a step exists above $n/3$ since the codimensions there are nonincreasing and $O(b/\ell)=o(n)$. For $`R=G_i`$ the [consecutive width argument](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial) gives $`D'=\deg R=k_i`$, $m'-i\le D'+1$ and

~~~math
            B(m')\ge B(i)= f_R(i-D')+uD'.
~~~

The monotonicity follows by intersecting with the last-coordinate hyperplane. Set $t=i-D'\asymp n$. By the [angular width comparison (4), (6), (7)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) between $\lceil t/2\rceil$ and $t$,

~~~math
        E_R(t)-E_R(\lceil t/2\rceil)
          \ll D'+\frac{E_R(t)+D'}{\ln(t/D')}\ll b/\ell.
~~~

Concavity therefore gives $`E_R(n)-E_R(t)\ll (n-t)b/(n\ell)`$. Here $n-t=L+O(D'+1)$ and $`H_R=H\le s`$, so

~~~math
          f_R(n)-f_R(t)\le LH+O(\epsilon_L).
~~~

Combining with the global comparison proves the lower bound at $m'$. In fact the retained term $uD'$ gives $`k_{m'}\le D'\ll\epsilon_L`$ in this case as well.

### Intersections and line counts

We use the intersection estimate for a symmetric set $Q=-Q$ and $y\ne0$,

~~~math
         |jQ\cap y(jQ)|\le\frac{|(j+1)Q|^2}{|Q+yQ|}
                         \qquad(j\ge1).
~~~

Indeed add and subtract the common element to the two summands of a fixed representative for each output. The sum recovers the output, hence the common element. In particular (1), (2) give

~~~math
       \ln|2D\cap x^t(2D)|\le b_t+O(\epsilon_t)\qquad(0\le t\le n).
~~~

Normalize $\min I=0$, which only rescales the sets. The first bound from above follows by taking the extreme sites. For the lower bound assume $`L\lambda<b`$, since zero suffices otherwise. Then $L\le n/2$ by (2) and smallness of $c$. Take a largest fiber of $`A_{n-L}+x^n A_{n-L}`$. Subtract one pair from every pair in this fiber and multiply the second-coordinate differences by $x^L$. They are distinct and have signed representations on both $[L,n)$ and $[L-n,0)$. These intervals are contained in $[i,i+n)$ and $[i-n,i)$, respectively, for every $0\le i\le L$. Thus all the values belong to $`D_I`$. As the original output set lies in $`A_{2n-L}`$,

~~~math
          \ln|D_I|\ge 2S_{n-L}-S_{2n-L}
                    \ge b-L\lambda-O(\epsilon_L).
~~~

Here $`S_{2n-L}\le S_{2n}-LH+O(\epsilon_L)`$ by the approximate chord inequality on $[2n-L,4n]$ at $2n$, using $`(S_{4n}-S_{2n})/(2n)=H+O(b/(n\ell))`$ by the [slope comparison (7)](a-sharp-cutoff-for-zero-paths-and-greedy-codes.md#separating-the-two-counts). This proves the first estimate.

Subtracting one fixed pair in a largest fiber of $`D_I+x^h D_I`$ puts its second-coordinate differences in $x^L(2D)\cap x^{-h}(2D)$. This proves the upper bound for $`U_{D_I}(x^h)`$ and hence the lower bound for the second log count by averaging, since $`2b_L-b_{L+h}=b_L+\min(h\lambda,b_L)`$.

For the other direction the trivial bound $`|D_I|^2`$ suffices when $(L+h)\lambda\ge b$. Otherwise put $Q=D+x^hD$. Then $`D_I+x^hD_I\subseteq Q\cap x^LQ`$ and $Q+x^L Q$ contains $D+x^{L+h}D$. We have $`\ln|2Q|\le\ln|Q|+O(s^\eta b)`$ by (2). Indeed adding another copy of either summand costs at most the log ratio $`|4D|/|D|`$ by the [disjoint translate estimate](a-greedy-code-and-the-zero-paths-at-one-cut.md#proof-by-disjoint-translates). Hence

~~~math
 \begin{aligned}
       \ln |D_I+x^h D_I|
          &\le 2\ln|2Q|-\ln |D+x^{L+h}D|
           \le 2(b+h\lambda)-(b+(L+h)\lambda)+O(\delta).
 \end{aligned}
~~~

This is the desired upper bound. Averaging gives the remaining estimate in (10).

In particular for any number of layers with $L=O(h)$ and $h/n\gg s^\beta$ as after (1), all errors in (10) are $o(hb/n)$. Up to the cutoff, taking these intersections removes $L\lambda$ from the initial log size while preserving the same gain $h\lambda$ at the next delay. The estimates are compatible with that linear profile and do not exclude a decreasing minimum rate.

## Endpoints with arbitrarily small relative losses over three doublings

The hypothesis on $r(8n)$ can be imposed on the [necessary sequence (13)–(14) for failure](a-poisson-integral-of-the-multiplicative-spectrum-and-the-abel-sum.md#a-common-exponential-law-on-a-growing-interval). More precisely assume uniform exponential growth fails. Use the mesh there with $N=2^i$, $`s_i=r(N)`$, $`L_i`$ the least power of two at least $`s_i^{-\beta}`$, $`h=N/L_i`$, $n=N+jh$ and $`0\le j<L_i`$. Take $\beta$ sufficiently small, in particular $`2\beta<\eta`$. As in that result put $`M=\lfloor L_i^{1/3}\rfloor`$ and

~~~math
                a_{i,j}=\frac S h\ln\frac{g_*(n)}{g_*(n+h)},
~~~

where $`g_*`$ is nonincreasing, $`G_*(t)=t g_*(t)`$ is nondecreasing and concave, and $`\ln(g_*(v)/r(v))=o(1)`$ uniformly on the tail. Write $`\mathcal D_{i,j}`$ for the simultaneous error defined just before (13) there.

There are endpoints satisfying that result's (14) and also, uniformly over all winners there,

~~~math
 \boxed{\begin{aligned}
     & r(8n)/s\to1,\qquad b/S\to0,\qquad
        a_{i,j}\sim b/n,
     \\ & g_D(x^t)=\min\{b,t(s-a_{i,j})\}+o(tb/n)
              \qquad(\lceil h/M\rceil\le t\le n).
 \end{aligned}}                                                       \tag{11}
~~~

To see this, use the exact identity and summable bound there, with some $\gamma>0$,

~~~math
       B_i=\ln\frac{g_*(2^i)}{g_*(2^{i+1})}
           =\sum_{j=0}^{L_i-1}\frac{h a_{i,j}}S,\qquad
       \sum_{i\ge I}s_i^{-\gamma}
           \sum_{j=0}^{L_i-1}\frac{\mathcal D_{i,j}}S
                     \ll s_I^\gamma .                                \tag{12}
~~~

Under failure $`\sum_i B_i=\infty`$ but $`\sum_{i\le J}B_i=O(\ln(2J))`$ on the tail, by $`s_i\gg i^{-3}`$. Concavity gives

~~~math
       G_*(4N)\le3G_*(2N)-2G_*(N),\qquad
       B_{i+1}\ge-\ln\left(1-\frac{e^{B_i}-1}{2}\right)\ge B_i/2.
~~~

For every fixed $\tau>0$, consider the stages $i$ with $`B_i,B_{i+1},B_{i+2},B_{i+3}<\tau`$. Their $`B_i`$ still have divergent sum. Indeed if there are only finitely many indices with $`B_i\ge\tau`$ this is immediate. Otherwise these indices have zero density by the logarithmic bound. Infinitely many are therefore followed by at least four stages below $\tau$, and the first of these has $`B_i\ge\tau/2`$.

Consequently there are arbitrarily late endpoints in the selected stages with $`a_{i,j}>0`$ and $`s_i^{-\gamma}\mathcal D_{i,j}/(ha_{i,j})`$ arbitrarily small. Otherwise (12) would bound the sum of $`B_i`$ there. Let $\tau\to0$ by diagonal selection. This proves (14) of the cited result along a sequence where

~~~math
       0\le\ln\frac{s}{r(8n)}
           \le \ln\frac{g_*(N)}{g_*(16N)}+o(1)\le4\tau+o(1).
~~~

Here $r(8n)\le r(n)$ by concatenation at the algebraic winner. It follows from (2) and $Z\le 2n(s-r(2n))$ that $b/S\to0$.

Write $`a=a_{i,j}`$. At the reference delay $h$, (14) there with the original character probability and [the comparison (5), (7)](a-poisson-integral-of-the-multiplicative-spectrum-and-the-abel-sum.md#at-one-length) give

~~~math
            g_A(x^h)=h(s-a)+o(ha)+O(s^\eta b),
~~~

decreasing $\eta$ in advance if necessary. The $\ln(2n)$ error is $o(ha)$ by the first line of (14) there. On the other hand the short increment bound gives $`g_A(x^h)=h\lambda+o(hb/n)`$ since $h/n\asymp s^\beta$. Hence $`|a-b/n|=o(a)+o(b/n)`$, proving the equivalence in (11). Finally $t/n\gg s^{4\beta/3}$ throughout the displayed range, so (1) gives the remaining assertion.

One can require that even the largest tested delay $Mh$ in (14) lie well below the cutoff if there are sufficiently large individual dyadic losses. Specifically fix $`0<\xi<\min(\gamma,2\beta/3)`$. If $`B_i\ge s_i^\xi`$ infinitely often, one can take the endpoints in (11) with $b/S\gg s^\xi$ and hence $Mh=o(b/s)$. When $`B_i\to0`$ use those infinitely many stages. Otherwise use the first stage after an index with loss at least $\tau$ followed by four losses below $\tau$, as above, choosing it sufficiently late to have $`\tau/2\ge s_i^\xi`$ before decreasing $\tau$. In either case take only $j$ with $`a_{i,j}/s\ge B_i/2`$. The other indices contribute at most $`(B_i/2)\sum_j h/n\le B_i/2`$ to (12). Among the retained indices the smallest ratio $`s_i^{-\gamma}\mathcal D_{i,j}/(ha_{i,j})`$ is at most $`O(s_i^\gamma/B_i)=o(1)`$ by the tail bound in (12). This proves the refinement. If $`B_i<s_i^\xi`$ eventually, (11) still holds but may already be testing the overlap above its cutoff.
