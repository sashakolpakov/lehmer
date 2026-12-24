# Choosing a prime-field alphabet after seeing the exterior sites

## Every small alphabet at once

Use the [retained powers and sample size](the-number-of-small-binary-sumsets-below-the-growth-scale.md#lists-covered-by-the-formula) that would occur under failure of uniform growth. Work in the original prime cycle with $`y_i=x^{ri}`$ for $`0\le i<n`$. Write $`A(V)=\sum_{i\in V}\{0,y_i\}`$, $`h=n^{-1}\ln|A([0,n))|`$, $L=\ln(nh/b)$ and $d=b/L$. All logs here are natural.

Fix $\tau>1$ and condition a uniform $b$-set $I$ on $`|A(I)|\le 2^{\tau d}`$. With high conditional probability there is a partition $I=J\sqcup O$ as in the [law for the positions](which-positions-can-change-without-changing-the-binary-sum.md#a-conditional-law-for-the-positions-themselves), with $`|O|=\lfloor(\tau-1)d\rfloor`$. Then $`\ln|A(J)|=(\ln 2+o(1))d`$. For **every** alphabet $`D\subseteq\mathbb F_p`$ of size $`2\le q\le q_0`$, where $`q_0\ln q_0=o(L)`$, one simultaneously has

~~~math
 \boxed{\displaystyle
   \max_{u\in\mathbb F_p}
   \#\{(a_i)_{i\in O}\in D^O:\ \sum_{i\in O}a_i y_i\in u+A(J)\}
       \le q^{o(d)}.}                                                \tag{1}
~~~

Consequently

~~~math
       \left|A(J)+\sum_{i\in O} D y_i\right|
                \ge |A(J)|\,q^{|O|-o(d)}.                             \tag{2}
~~~

For each fixed positive tolerance in the $o(d)$ terms, the conditional probability of failure is at most $\exp(-c b)$ for some $c>0$. The same conclusions hold with the [additional conditioning (2)](which-positions-can-change-without-changing-the-binary-sum.md#how-often-every-proposed-outside-set-contains-changes) and corresponding sizes $`|O|=\lfloor(\tau-w)d\rfloor`$, $`\ln|A(J)|=(w\ln2+o(1))d`$.

The alphabet can depend on the sample. For example, take $k$ shifts $`s_1,\ldots,s_k`$ chosen after seeing the positions, with distinct binary sums on the $k$ powers $`x^{s_j}`$. If $k2^k=o(L)$ then adding $`\sum_{j=1}^k x^{s_j}A(O)`$ to $A(J)$ gains $`k|O|-o(kd)`$ bits. Each layer can use every exterior site. The shift multipliers can even be replaced by any $k$ elements with distinct binary sums. This follows from (2) with $D$ the set of their subset sums. For power shifts one can take $k$ proportional to $L$ as shown in (7) below.

## An estimate with a prescribed target set

Fix $l\sim a d$ for a constant $a>0$, and draw a uniform $l$-set $O$ outside any fixed set $V$ of at most $b$ sites. Fix a nonempty $`B\subseteq\mathbb F_p`$ of log size at most $Cd$ for a constant $C>0$. Denote the maximum in (1), using $B$ instead of $A(J)$ and also maximizing over $q$-element sets $D$, by $`M_q(O,B)`$. For every fixed $\theta>0$,

~~~math
 \boxed{\displaystyle
       \frac1b\ln\Pr\{\exists\,2\le q\le q_0:
                      M_q(O,B)\ge q^{\theta d}\}\le -\theta+o(1).}    \tag{3}
~~~

This is uniform in $B,V$. The bound is sharp when maximizing over $B$ with $V$ empty and $`0<\theta<a`$, even for a single prescribed size $q$ in this range.

A union bound over all alphabets would cost a factor comparable to $p^q$. Instead we keep a basis of the linear constraints on the alphabet as positions are revealed. At all sites between increases of the rank, one fixed alphabet can replace the original one on the difference equations that matter.

## A single equation with fresh sites

Write $H$ for the log measure of the lift. We have $nH\sim b e^L$, $L\to\infty$, $L=o(\ln(1/H))$ and $f\ln(4n)=o(d)$ for the degree $f$. Put $\lambda=H/L$. With averaging over uniform additive characters of the prime cycle,

~~~math
      \ln\mathbb E_\chi\exp\left(\lambda\sum_{i\lt n}\Re\chi(y_i)\right)
        \ll nH e^{-c_1 L^3}+n\lambda^2=o(d)                         \tag{4}
~~~

for some $`c_1>0`$. The [signed-product estimate in the proof of (6)](which-positions-can-change-without-changing-the-binary-sum.md#estimates-used-in-the-proof) bounds the integral of the product of linear factors. To obtain (4) use $\exp(t)\le(1+t)\exp(O(t^2))$ for $`|t|\le\lambda`$. The error is $o(d)$ since $H e^L\to0$.

Let $F$ be any fixed nonempty symmetric set of nonzero coefficients in the prime cycle. In the product of linear factors replace $`\Re\chi(y_i)`$ by the average of $`\Re\chi(v y_i)`$ over $v\in F$. The product is nonnegative, and its integral is at most $\exp(o(d))$ by bounding it by the corresponding exponential and applying Jensen over $v$ in (4), since each $v$ permutes the characters. Every Fourier coefficient is bounded by this integral, and counts terms with nonnegative weights. In particular, for each fixed target it bounds the number of ways to use exactly $m$ distinct sites with coefficients in $F$ to hit that target, times $`(\lambda/|F|)^m`$.

After any previous exposures of at most $O(b)$ sites, consider $m$ fresh labels drawn uniformly without replacement from the remaining sites, where $m\le l$. For a fixed nonempty target set $T$, the probability of assigning coefficients in $F$ to **all** the fresh sites to reach $T$ is at most

~~~math
       \exp\big(-mL+O_a(m)+m\ln|F|+\ln|T|+o(d)\big).                 \tag{5}
~~~

Indeed the support must be the entire set of those labels. The inclusion probability for any specified support is at most $(l/(n-O(b)))^m$, and $`l/(n\lambda)=O_a(e^{-L})`$. The sets $F,T$ can depend on earlier exposures.

## Recording the rank increases

Order the sample by independent random labels $1,\ldots,l$. Fix a successful alphabet of size $q$ and write it as $`\alpha_1,\ldots,\alpha_q`$. Write $`Y_i`$ for the element $y$ at label $i$. Suppose $\mathcal F\subseteq [q]^l$ is a family of words with sums in one translate of $B$. For each word $u$ choose $`b_u\in B`$ by subtracting the common translation from its sum.

For a pair $u,v$ agreeing after site $i$ form the vector

~~~math
   \left(\sum_{j\le i}Y_j(e_{u_j}-e_{v_j}),\ b_v-b_u\right)
                           \in\mathbb F_p^{q+1},
~~~

where $`e_j`$ are standard basis vectors. It annihilates $`(\alpha_1,\ldots,\alpha_q,1)`$. The spaces spanned by these vectors increase with $i$ and have dimension at most $q$. Mark any site where the dimension increases. Record a basis increment there, using for each of at most $q$ basis rows in total the two prefix words and two elements of $B$. Together with all marked indices and their rank jumps, this costs at most

~~~math
          O\big(q(l\ln q+\ln|B|+\ln(l+1)+\ln(q+1))\big)=o(b)
~~~

in log cardinality. Here $d\gg\ln b$ by the lift bounds. These records are combinatorial. No values $`Y_i`$ need be recorded.

Process the intervening unmarked runs, and the marked sites, in order. At the beginning of each unmarked run the recorded rows up to that point are known by evaluating on the sites already exposed. Choose deterministically any vector $`(\beta_1,\ldots,\beta_q,1)`$ annihilating those rows with the first $q$ entries distinct, stopping if none exists. A successful record always allows this choice. For any two members of $\mathcal F$ agreeing strictly after this run, their row lies in the span already recorded. Thus the corresponding equation holds with the substitute alphabet $\beta$, even if the original alphabet depended on every future site.

## Paying for the variation of the words

At each unmarked run $R$ let $`N_R`$ be the maximum number of distinct patterns on $R$ among words of $\mathcal F$ with a common suffix strictly after $R$. Building words from right to left gives

~~~math
                  \ln|\mathcal F|\le q\ln q+\sum_R\ln N_R,
~~~

since at most $q$ marked sites were omitted.

Fix a large integer $k$. For the maximizing suffix choose $k+1$ words whose varying sites in $R$ number at least

~~~math
                  m_R\ge\log_q N_R-
                          \frac{|R|\ln2+1}{k\ln q}.                  \tag{6}
~~~

Indeed sample the patterns independently and uniformly from the $`N_R`$ choices, allowing repetitions. Given the first one, the probability of varying only on a specified set of $m$ sites is at most $`(q^m/N_R)^k`$. Summing over at most $`2^{|R|}`$ sets with $m$ below the displayed threshold gives a probability less than one. Choose any representatives with the prescribed suffix.

Assign each varying site to the first of the subsequent $k$ words differing there from word one. Expose these groups of fresh sites in order within $R$, leaving the unassigned sites for last. For each group compare its word with the first one using the substitute alphabet. On this group all coefficients belong to

~~~math
                          F=\{\beta_i-\beta_j:i\ne j\}.
~~~

The difference can involve only earlier runs, marked sites already seen, and earlier groups of this run, besides the present group. Thus its target belongs to $B-B$ plus signed differences of readings on earlier sites, a set of size at most $`|B|^2 q^{2l}`$ known at this step. In particular the coefficients on the fresh sites need not be recorded.

For rigor, union over the previous records and the assignments of sites to groups before sampling, costing an additional factor at most $(k+1)^l$. Given a record, test just the necessary equations above. Apply (5) conditionally to each nonempty group, since the sites for all preceding tests are already exposed. There are at most $k(q+1)$ groups. For fixed $k$ the total cost of the positive terms in (5) is $`O_{a,C,k}(qd\ln q)+o(b)=o(b)`$. On the event $`|\mathcal F|\ge q^{\theta d}`$ we must have

~~~math
          \sum_R m_R\ge \theta d-q-
                         \frac{l\ln2+q+1}{k\ln q}.
~~~

Consequently the upper bound on log probability divided by $b$ is $`-\theta+O_a(1/k)+o(1)`$, including the union over $q$. Letting $k$ tend to infinity after the limit proves (3).

## Attainment and application to the conditional family

For attainment choose $V$ empty and let $B$ be the binary sums on the first $m=\lfloor(Cd-f\ln(20n))/H\rfloor$ positions. As in the [segment calculation](the-cost-of-adding-random-powers-to-an-arbitrary-set.md#at-the-retained-powers),

~~~math
               m\sim Cd/H,\qquad mH\le\ln|B|\le Cd.
~~~

Take $`D=\{0,\ldots,q-1\}`$. The same embedding box for digits up to $q$ gives

~~~math
                   \ln|B+(q-1)B|\le mH+f\ln(20nq)
                                     \le\ln|B|+o(d)
~~~

where $(q-1)B$ denotes repeated addition. If $j=\lceil(\theta+\epsilon)d\rceil$ of the selected sites lie in the segment, restrict to words with zero digits elsewhere. Among the translates $u+B$ with $u\in(q-1)B-B$, at least one contains at least $`q^j|B|/|(q-1)B-B|`$ such words, counted with multiplicity, by counting pairs of a word and an element of $B$. The denominator equals $`|B+(q-1)B|`$ since $-B$ is a translate of $B$. For $`0<\epsilon<a-\theta`$ this suffices. The log probability of exactly $j$ hits is $-jL+o(b)$ by the hypergeometric formula since $m/l\to\infty$ and $\ln(m/n)=-L-\ln L+O(1)$. Let $\epsilon\downarrow0$.

Finally use the [partition proof](which-positions-can-change-without-changing-the-binary-sum.md#recovering-the-partition-under-either-conditioning) at $w=1$ or under the extra conditioning. Write $`B_0`$ and $Q$ as there. The conditioning event has log probability $`b(B_0-Q(w))+o(b)`$. For each small fixed $\alpha>0$ the proof produces an intermediate $J'$ of size $\lfloor b-(\tau-w-\alpha)d\rfloor$ with $`S(J')=\log_2 |A(J')|\le\tau d`$ and tests on $J'$ alone costing at most

~~~math
        \exp\big(b(B_0-Q(\max(1,w-\alpha)))+o(b)\big)
~~~

in probability on a uniform set of that size. Outside conditional exceptions of probability $\exp(-\Omega(b))$, such a witness exists. For a fixed tolerance $\theta>0$ choose $`\alpha<\theta/4`$ so small that $`Q(w)-Q(\max(1,w-\alpha))<\theta/4`$. Apply (3) at threshold $\theta/2$ to $V=J'$, $B=A(J')$ and the rest of the sample, using $a=\tau-w-\alpha$. The gain in the exponent survives conditioning and the $\exp(o(b))$ choices of labels for $J'$. On moving at most $\alpha d+O(1)$ positions from $J'$ to the outside, the maximum multiplicity in a translate increases by at most $q^{\alpha d+O(1)}$ since we can fix those digits and $A(J)\subseteq A(J')$. This proves (1), as $\theta$ was arbitrary. The argument applies to any partition obtained this way. Changing $o(d)$ further sites preserves (1) by fixing extra digits and covering the new target by $2^{o(d)}$ translates of the old one.

For (2), count pairs of a digit word and a point of $A(J)$ by their sum. The multiplicity is at most the maximum in (1) because $-A(J)$ is a translate of $A(J)$.

## Many shifted copies chosen after seeing the sample

For power shifts one gets a longer range. Fix $`0<\epsilon<1`$ and any $k\ge1$ with $k\ln 3\le(1-\epsilon)L$. Choose any $k$ shifts $`0\le s_j<n`$ for which the $k$ powers $`x^{s_j}`$ have distinct binary sums, and take $D$ to be their subset sums. Simultaneously for all such choices the maximum in (1) is at most $2^{o(kd)}$. In fact any two words in the same translate test agree, as entire $k$-bit blocks, at all but $o(d)$ exterior sites. Thus

~~~math
       \left|A(J)+\sum_{j=1}^k x^{s_j} A(O)\right|
               \ge |A(J)|\, 2^{k|O|-o(kd)}.                           \tag{7}
~~~

The conclusion also applies to the first $k$ powers of $x^r$ at the retained stride. For this last assertion the degree exceeds $k$ by an elementary argument. If the lift has conjugates $`z_1,\ldots,z_f`$, simultaneous pigeonholing in $32^f$ equal boxes of angles gives $1\le t\le32^f$ with every $`z_j^t`$ within angle $2\pi/32$ of the positive ray. If $tH\le 1/10$ then $`e^{-1/10}\le |z_j^t|\le e^{1/10}`$ by the unit norm, giving $`|z_j^t-1|<1/2`$ for every conjugate. This contradicts the nonzero integer norm of the difference. Thus $f\gg\ln(1/H)$ and $L=o(f)$.

For each shift tuple, $`F=(D-D)\setminus\{0\}`$ has at most $3^k$ elements. Two words landing in a common translate of $B$ and differing in $m$ places have a nonzero coefficient in $F$ at each of those places, with target in $B-B$. For $m\ge\theta d$, (5) gives log probability at most $-\epsilon\theta b+o(b)$ after union over the at most $2^l$ supports. Union over all such tuples, and the extra tuple at the retained stride, still costs $\exp(o(b))$ since $L\ln n=o(b)$. To see the latter, use $f\ln(4n)=o(d)$.

In the conditional proof of (1), choose $`\alpha<\epsilon\theta/4`$ so the exponent loss in choosing $J'$ is below $\epsilon\theta/4$. To move $\alpha d+O(1)$ sites from $J'$ to $O$, enlarge $B-B$ by adding all differences on the moved sites with coefficients in $D-D$. These sites are already exposed. The additional log cost is at most $(\alpha d+O(1))k\ln3\le\alpha b+o(b)$ and the choice of moved sites costs $o(b)$. Thus after conditioning no two words can differ on $\theta d$ or more of the original outside sites except with exponentially small probability. Including the moved sites costs at most $\alpha d+O(1)$ further disagreements. This proves the assertion to any fixed tolerance. A ball of radius $o(d)$ on $O$ in an alphabet of size $2^k$ has at most $2^{o(kd)}$ elements. Pair counting now proves (7).

Arbitrary multipliers with distinct binary sums, in place of power shifts, are allowed in (7) whenever $k^2=o(L)$. For this repeat the basis argument with the $q=2^k$ symbols labelled by their binary vectors in $`\mathbb F_p^k`$. Use those vectors in place of the coordinate vectors $`e_i`$, and regard a multiplier tuple as the unknown vector in the annihilating functional. At every choice of substitute require that all $2^k$ digit values be distinct. The rank can increase at most $k$ times, so the logarithmic cost of the records and fresh-site tests for any fixed number of pattern draws per run is now $O(kd\ln q)=o(b)$. Equation (6) still counts $q$-letter patterns. All other steps in the multiplicity proof apply unchanged.

The extension to arbitrary multipliers concerns multiplicity and (7). Pairwise agreement can fail already for two adaptive multipliers. Split $O$ into two nearly equal parts $E,F$ with sums $e,f$. The single-layer agreement statement implies that $e,f$ are nonzero and $e\ne\pm f$ with high conditional probability. Otherwise two binary words with equal sums differ on at least half the sites up to rounding. The two multipliers $f,-e$ thus have distinct binary subset sums. But using the first multiplier on $E$ and the second on $F$ gives zero, the same reading as using neither anywhere.

## A sufficient lower bound entirely in the prime cycle

For instance use the dyadic widths, minimizing pairs, retained strides and positive-rate alternative of the [finite test for small sumsets](the-number-of-small-binary-sumsets-below-the-growth-scale.md#a-sufficient-inequality-entirely-in-the-prime-cycle). At the small-rate widths take $V$ empty, $l=\lfloor d\rfloor$, $`q_0=\lfloor\sqrt L\rfloor`$ and require $1\le l\le n$, $L>4$. It suffices to prove that for some fixed $\epsilon>0$ one can choose a nonempty $B$ of log size at most $d$ before sampling such that

~~~math
           \Pr\left\{\exists\,2\le q\le q_0:
                    M_q(O,B)\ge q^{d/2}\right\}
                  \ge \exp\big((-1/2+\epsilon)b\big).
~~~

Indeed failure of uniform growth would give (3) on every sufficiently large retained dyadic index, contradicting the fixed gain on a set of indices of divergent reciprocal sum. The alphabet, translation and family of words are completely adaptive in this test. Obtaining that gain is open.
