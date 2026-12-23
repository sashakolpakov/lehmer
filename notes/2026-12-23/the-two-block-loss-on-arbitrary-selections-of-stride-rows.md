# The two-block loss on arbitrary selections of stride rows

The [two-block test](an-abel-limit-for-the-loss-from-joining-two-ordinary-blocks.md) concerns one ordinary scalar count. We show it bounds the discrepancy **per selected row** for arbitrary collections of strides on the same bits. The collection can be as small as a single row from each of a few long strides. We also give an exact entropy lower bound for masks admitting a common tiling.

## A finite inequality

Use the [maximal stride test](from-the-maximal-stride-to-one-ordinary-sum.md#a-test-stated-in-finite-groups), $B=2^n$, $`t=T_n`$, and any input passing at $t$. Let $`S_m`$ be the log ordinary binary count at length $m$ and set

~~~math
                   D=2S_B-S_{2B},\qquad h=S_B/B.
~~~

Assume $t$ sufficiently large and $`h\lt2h_B`$, where $`h_B`$ is the least positive log Mahler measure of units of degree at most $B$. This holds for **every** passing input on a set of indices of natural density one if uniform growth fails, by [the estimates (3) and (4)](two-prime-factors-and-the-ordinary-count-at-the-last-stride.md#the-contradiction-assumption).

Choose any set of at most $t$ positive steps. They can be arbitrarily large. Take $k\ge1$ nonempty finite arithmetic progressions of positions, using those steps, each of length at most $B$. At the same step the progressions must be disjoint. Positions belonging to different steps can overlap arbitrarily. Read each progression from weight one,

~~~math
     y_l=\sum_{j=0}^{m_l-1} \epsilon_{u_l+i_l j}x^j\bmod p,
             \qquad 1\le l\le k ,
~~~

using a **single** binary word long enough to include all the positions. Write $N$ for the number of distinct tuples. Then

~~~math
        \boxed{\displaystyle
          D\gg \frac1k\left|\ln N-h\sum_{l=1}^k m_l\right|.}          \tag{1}
~~~

For each set of steps there is one stationary binary process for which (1) holds with the Shannon entropy of the tuple in place of $\ln N$, simultaneously for all choices of progressions. This process need not have independent digits.

For example, take any $k$ different strides through $t$ and an arbitrary arithmetic progression of length $m=\lfloor B/t\rfloor$ with each step, contained in the word. Under failure of uniform growth, on a set of natural density one,

~~~math
              \ln N=(1+o(1))\, k m h                                 \tag{2}
~~~

uniformly over all these choices. Indeed $`D\le2(S_B-BH)\ll Bt^{-7/3}\ln^{2100} t`$ there by [the estimate through shorter lengths](the-two-block-loss-up-to-logarithmic-factors.md#the-scale-of-the-loss), with $H\sim h\sim (\ln 2)/(150t)$ the lifted log measure. This also works down to $m\ge B/t^\gamma$ for any fixed $`0<\gamma<4/3`$. The total error in (1) for one row per stride is a factor of order $t$ smaller than the error obtained by first comparing every row to the full array.

## Including different powers

We prove a more general version. Fix a finite collection $\mathcal P$ of pairs $(i,q)$ of positive integers with distinct ratios $q/i$ and

~~~math
                      \sum_{(i,q)\in\mathcal P} q\le4t .
~~~

At pair $(i,q)$ use step $i$ and read at $x^q$. Require disjointness only within each pair. Give a progression of length $`m_l`$ and power $`q_l`$ the effective length $`b_l=q_l m_l`$ and require $`b_l\le B`$. In (1) replace $`m_l`$ in the sum by $`b_l`$. The additional hypothesis is that each $q$ preserves the degree of the lifted unit. No such hypothesis is needed in (1). Even the very same progression can be used at several powers within this budget.

## A single process for all complete strides

Take the [native lift](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#a-strict-margin-at-every-passing-input) $\alpha$ of degree $d$ and log measure $H$. We have $tH\le(\ln2)/150$, and the modular binary partitions through length $2B$ agree with the native ones by the norm bound $d\ln(2B)+2BH\lt\ln p$.

For any $I\subseteq\mathcal P$, let $`Y_I(L)`$ be all complete stride readings on a length-$`L`$ word, using the pairs in $I$. For $(i,q)$ these are the $i$ rows of step $i$ with powers of $\alpha^q$ restarting at one in each residue class. We claim there is one stationary binary process satisfying

~~~math
                 \mathsf H(Y_I(L))\ge L H\sum_{(i,q)\in I} q                         \tag{3}
~~~

for every $I$ and $L$. This part only needs $H\sum q\le 1/50$ in addition to degree preservation and distinct ratios.

For each pair and each contracting conjugate $\beta$ of $\alpha^q$ use $i$ coordinates, with cyclic shift

~~~math
            (z_0,\ldots,z_{i-1})\mapsto (\beta z_{i-1},z_0,\ldots,z_{i-2}).
~~~

For $i=1$ the map is multiplication by $\beta$. Use conjugate symmetry and let $T$ be the direct sum, with input vector $v$ equal to the first basis vector in every summand. The vector is cyclic. The roots of the polynomials $X^i-\beta$ are simple and disjoint between summands since their absolute logarithmic heights are $qH/(di)$ for different pairs, and the $`i`$th power distinguishes the different conjugates at a fixed pair. The absolute determinant is $\exp(-H\sum q)$. Thus the [triangular rounding theorem](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) gives positive Lebesgue volume to the compact set

~~~math
                C=\left\{\sum_{j\ge0}\epsilon_jT^jv:\ \epsilon_j\in\{0,1\}\right\}.
~~~

For any $M$ take a uniform point of $C$ and choose the first length-$`M`$ binary prefix in lexicographic order whose cylinder contains it. This is measurable since the cylinders are compact. Let $`C_I`$ denote projection to the summands with pairs in $I$. Given a value of $`Y_I(M)`$ the point projects inside one translate of $`T_I^M C_I`$. The other coordinates lie in $`C_{I^c}`$. Thus every atom has probability at most

~~~math
           \exp\left(-MH\sum_{(i,q)\in I}q\right)\frac{\mathrm{vol}(C_I)\mathrm{vol}(C_{I^c})}
                                   {\mathrm{vol}(C)} .
~~~

In particular $`\mathsf H(Y_I(M))\ge MH\sum_{(i,q)\in I}q-O_I(1)`$ with the lift and strides fixed.

Repeat this random word periodically with a uniform random phase. The new process is stationary. For any fixed $L$, split the original word into full length-$`L`$ blocks starting at one offset modulo $L$, dropping fewer than $2L$ boundary bits. The complete readings on the blocks and the boundary bits determine the original readings by multiplication by powers of $`T_I`$ in the contracting coordinates, or by shifting the residue labels and multiplying by powers of $\alpha$ natively. Sum the entropy inequalities over the $L$ offsets. By concavity of entropy the phase mixture on an $L$-block has entropy of its readings at least

~~~math
             \frac LM\left(\mathsf H(Y_I(M))-2L\ln 2\right).
~~~

Here the omitted wrapping windows add nonnegative entropies to the phase average. Pass to a subsequence on which all finite word laws converge as $M\to\infty$. The consistent limiting laws define the required stationary process, and continuity of finite entropy gives (3).

## An exact lower bound from tiling

For each $(i,q)\in I$ choose a finite set $`J_{i,q}`$ of nonnegative positions, meeting each residue modulo $m$ exactly once. Record its contributions to every row of step $i$, with their native powers of $\alpha^q$. Write $Z$ for this joint observation. Then

~~~math
                     \mathsf H(Z)\ge mH\sum_{(i,q)\in I}q .                         \tag{4}
~~~

Indeed the translates of every $`J_{i,q}`$ by $m\mathbb Z$ partition the integers. Take the same translates for every stride. A translated observation has the original entropy by stationarity and the invertible permutation and scaling of the rows at each stride. The joint observation on $L$ consecutive translates determines $`Y_I(Lm)`$ with the help of a bounded number of boundary bits, since the masks are fixed. Apply (3) and let $L$ tend to infinity.

In particular one progression per pair of common length $m$ qualifies whenever $\gcd(m,i)=1$ throughout $I$. For a single progression per pair with $mq\le B$, the conclusion transfers directly to the modular readings by restarting each progression at one and using the norm bound, including when the progressions cross or share their initial position.

## Controlling each selected row

Let $`E=S_B-BH`$. The [fitted gcd comparison (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) at length $B$ gives a unit polynomial $F$ vanishing at $\alpha$ with log measure at most $h$. Since $`h\lt2h_B`$ it has no additional nontorsion factor, counting multiplicities. Thus its log measure is $H$. With $f=\deg F$ and $`J_F(B)`$ the log volume of the first $B$ coefficient shifts above $BH$, the same comparison and [two-block theorem (1)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md) imply

~~~math
           f\ln t+J_F(B)\ll E\ll D\le2E .                           \tag{5}
~~~

Here $`h\lt 2h_B\le 2H\ll1/t`$ and $`S_{2B}\ge2BH`$ by (3) applied separately to the single pair $(1,1)$. In particular $D\gg1$. By [the recurrence zonotope estimate (1)](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width), for each fixed $`C_0`$ and $m\le2B$,

~~~math
  \ln\left|\left\{\sum_{j\lt m} c_j x^j:
                  c_j\in\mathbb Z,\ |c_j|\le t^{C_0}\right\}\right|
                \le mH+O_{C_0}(D).                                  \tag{6}
~~~

For $f\le m\le B$ use monotonicity of $`J_F`$, translating the digit intervals. For $m\lt f$ use the digit count, and above $B$ concatenate. The ordinary binary partition lifts to $\alpha$, and the upper bound with larger digits uses only reduction from $F$.

Now fix the desired progressions. In an auxiliary word of very large length $M$, split every complete row at pair $`a=(i,q)=(i_a,q_a)`$ into consecutive sections of $`L_a=\lfloor B/q\rfloor`$ positions, with a possible shorter last section. A section of length $m$ records one reading at $\alpha^q$ restarted at one. Its entropy is at most $`qmH+C_1D`$ by (6), since the exponents fit inside an ordinary interval of length $qm\le B$ and the binary partition lifts. This only applies the norm bound to one short section, even for arbitrarily large $M$.

Let $`k_a`$ be the number of requested progressions for pair $a$. Order the pairs by decreasing $`w_a=k_a L_a`$, with any section order within each pair. For every auxiliary section $j$ of pair $a$ define the nonnegative cost

~~~math
       e_{a,j}=q m_{a,j}H+C_1D-
           \mathsf H(y_{a,j}\mid\text{all preceding sections}).
~~~

Here $`m_{a,j}`$ is its length. For any initial segment $I$ of the pair order the observed sections determine $`Y_I(M)`$. By (3), writing $`n_a\le M/L_a+i`$ for the number of sections of pair $a$, we have

~~~math
              \sum_{a\in I}\sum_j e_{a,j}\le C_1D\sum_{a\in I}n_a.
~~~

Multiply by consecutive drops of $`w_a`$ and sum, ending with a drop to zero. This gives

~~~math
                   \sum_a w_a\sum_j e_{a,j}\le C_1D\sum_a w_a n_a .
~~~

Suppose the requested pattern fits inside $[0,W)$. Translate it by a uniform integer in $[0,M-W]$. A progression meets at most two auxiliary sections in its pair. Conversely, a particular auxiliary section of pair $a$ can meet a given progression of that pair for at most $`2L_a`$ translations. Indeed the starts have to agree modulo $i$, and in that residue class the two intervals each have length at most $`L_a`$. Thus the expected total cost of all touched sections is at most

~~~math
       \frac{2}{M-W+1}\sum_a w_a\sum_j e_{a,j}
          \le \frac{2C_1D}{M-W+1}\sum_a k_a L_a(M/L_a+i_a)
          =(2C_1+o(1))kD ,
~~~

as $M$ grows for the fixed data. This argument removes any bound on the ambient length or step sizes.

Choose a translate attaining this bound. By the chain rule its touched sections jointly have entropy at least $H$ times their total effective length minus $O(kD)$, since conditioning only on preceding touched sections can only increase the conditional entropies. Split each touched section into the desired pieces and the complementary intervals. There are $O(k)$ pieces of each kind. Given all pieces we can recover the touched sections, and (6) bounds the cost of the complementary intervals by $H$ times their effective length plus $O(kD)$.

Finally concatenate the pieces of any progression crossing a section boundary. This loses at most $O(D)$ per progression. Indeed a fixed combined reading has at most $\exp(O(D))$ pairs of part values. Add to its fiber one representative pair per ordinary binary value at the full effective length $`b_l`$, splitting at the effective length of the first piece. The sums are distinct and lie in a product of two doubled ordinary sets, of total log size at most $`b_l H+O(D)`$ by (6). The number of representatives has log at least $`b_l H`$ by the ordinary contracting volume bound, or (3) applied separately to the pair $(1,1)$.

Stationarity transfers the resulting inequality to the original positions,

~~~math
              \mathsf H((y_l)_l)\ge H\sum_l b_l-O(kD).              \tag{7}
~~~

The upper bound follows by (6) on each requested progression. Changing $H$ to $h$ costs $O(kD)$ by (5), proving (1) and its extension.

## Reading a graph on all the sections

Here is the analogue of the [shifted graph inequality](one-power-loss-controls-every-shifted-graph-on-the-binary-rows.md) for sections of **different** strides and lengths. Fix $`C_0\gt0`$ and let $`k\le t^{C_0}`$. To each section assign a column $`v_l`$ of an integer matrix whose square minors have absolute value at most $`t^{C_0}`$. This includes incidence matrices of arbitrary directed graphs. Give it a delay $`0\le s_l\le B`$ and record just

~~~math
             Z=\sum_l v_l x^{s_l} y_l,\qquad
             R=\sum_{u=0}^{2B-1}
                       \mathop{\mathrm{rank}}_{\mathbb F_p}
                    (v_l:\ s_l\le u\lt s_l+b_l).
~~~

Then

~~~math
     \boxed{\displaystyle
       \mathsf H(Z)=hR+O_{C_0}(kD),\qquad
          \ln|\mathrm{supp}_{\rm all\ words}(Z)|=hR+O_{C_0}(kD).}     \tag{8}
~~~

To prove this, first permit all independent choices $`y_l\in A_{b_l}`$ of ordinary binary sums. This only enlarges the allowed set, since the actual reading uses the multiples of $`q_l`$ in its effective interval. Sort columns by increasing **end time** $`s_l+b_l`$, breaking ties arbitrarily. At each time choose an active basis by reverse order. As long as a column remains active, a later column once started stays active too. Thus column $l$ is chosen for an initial length $`a_l`$ of its interval and $`\sum a_l=R`$.

If $`a_l\lt b_l`$, express $`v_l`$ in terms of later columns already started by $`s_l+a_l`$. Clearing a nonzero basis minor gives an integer relation with coefficients bounded by $`t^{C_0}`$ and a nonzero coefficient at $l$ modulo $p$, by Cramer's rule. For a zero column take its own trivial relation. Choose a binary sum independently on the suffix $`[a_l,b_l)`$ and distribute this sum along the relation, multiplying in coordinate $j$ by the corresponding coefficient and $`x^{s_l-s_j}`$. The resulting vectors lie in the kernel of the output map. The suffix lies inside every used interval after aligning delays, by the end ordering. The choices are recoverable by triangularity. Their log count is at least $`H(\sum b_l-R)`$ by the ordinary volume bound. Add these kernel vectors to representatives of distinct outputs. The sums are all distinct, with coordinate $j$ a length-$`b_j`$ reading on polynomially bounded digits. By (6) this proves the upper bound $`HR+O_{C_0}(kD)`$.

For the reverse bound restrict independent choices to the prefixes $`[0,a_l)`$. Given the output and earlier values in the end order, apply a functional killing later columns starting strictly before $`w=s_l+a_l`$ and nonzero on $`v_l`$, whenever $`a_l\gt0`$. Such a functional exists since those columns do not span $`v_l`$. By completing to a column basis and clearing the determinant in Cramer's rule, its values on all columns are integers bounded by $`t^{C_0}`$ with the specified value nonzero modulo $p$. The current term lies before $w$ and the remaining terms after the cut. Both sides are readings on polynomially bounded digits. There are at most $`\exp(O_{C_0}(D))`$ possibilities for the current term. Indeed, to the pairs of values at this fixed sum add one binary representative pair per value of $`A_{2B}`$ split at $w$. All resulting pairs are distinct, of total log count at most $`2BH+O_{C_0}(D)`$ by (6), while $`S_{2B}\ge2BH`$.

Successive decoding therefore gives at least $`\exp(HR-O_{C_0}(kD))`$ distinct outputs. Adding their representatives to any one fiber on the independent product gives an injection into the product of the doubled ordinary sets. By (6) the fiber has log size at most $`H(\sum b_l-R)+O_{C_0}(kD)`$. The entropy of the actual correlated tuple from (7) can drop by at most this amount upon observing $Z$. This proves (8).

In particular any discrepancy of order $kB/t^{7/3-\epsilon}$ for any fixed $\epsilon>0$ in (1) or (8), on one passing input for a positive upper density of indices with growing $t$, would contradict the upper estimate used for (2). Forcing that discrepancy remains open.
