# The transition on every sparse scale of available positions

Consider the [unlabelled walk](from-one-increment-of-the-unlabelled-walk-to-the-full-binary-count.md#bounds) at an $n$-bit prime. We compare it with choosing a uniform set of $h$ available positions, revealing that set, and then summing exactly $j$ of its powers without revealing which ones. A sharp one-coordinate entropy inequality handles the cost of revealing availability.

If the Abel deficit tends to zero at the [lower endpoint in (9)](from-one-increment-of-the-unlabelled-walk-to-the-full-binary-count.md#the-tauberian-direction), the transition is determined at **every** scale $h\le n$ with $h/K\to\infty$. More generally when the Abel deficit tends to zero, almost all the entropy can occur with just $o(K)$ selected powers even after restricting the available set to $K(n/K)^{o(1)}$ positions. We give a consequence for simultaneous changes on disjoint masks, preserving the exact number of selected powers in each.

## A sparse sampling law

At $x$ of order at least $n$ in $`\mathbb F_p^\times`$, use positions $`0\le i<n`$ with values $`y_i=x^i`$. Use bits for entropy. Let $`V_m`$ be the entropy of the sum of $m$ independent uniform draws with replacement, with no labels revealed. Put

~~~math
  K=\min\{m\ge1: V_m\le m\},\qquad
  L=\ln(n/K),\qquad
  D=\frac1{V_K}\sum_{m=1}^K (1-e^{-m/K})(V_m-V_{m-1}).
~~~

For a fixed $h$-set $B$, write $`U_j(B)`$ for the entropy of a uniform $j$-subset sum on $B$. All claims about random $B$ use the uniform law on $h$-sets. Suppose $K/n\to0$ and

~~~math
        h/K\to\infty,\qquad 1\le j=o(K),\qquad
        m\ln(n/m)=j\ln(h/j),\qquad 0\lt m\le j ,
~~~

where $m$ is real. Then

~~~math
      V_{\lfloor m\rfloor}-o(K)\ \le\ U_j(B)
        \le\ \min\left(V_j,\log_2\binom hj\right)+o(K) .            \tag{1}
~~~

This holds in mean and with probability tending to one. The losses are uniform in these regimes. The following two consequences will be useful.

* Suppose $D\to0$. For **any** $h\le n$ with $\ln(h/K)\to\infty$ and $DL=o(\ln(h/K))$, some $j=o(K)$ gives $`U_j(B)=(1+o(1))K`$. For instance one may take

~~~math
                  j=\left\lceil K\sqrt{DL/\ln(h/K)}\,\right\rceil . \tag{2}
~~~

  In particular one may take $h=\lceil K\exp(\sqrt D L)\rceil$.

* If $D\to0$ and $DL\to(\ln2)/2$, for every $h/K\to\infty$ and $j\sim u K/\ln(h/K)$, with $u>0$ fixed,

~~~math
               \boxed{\displaystyle
                     U_j(B)/K\ \longrightarrow\ \min(1,u/\ln2).}    \tag{3}
~~~

  At $u=\ln2$ this is both the full entropy to first order and the logarithm of the number of available words to first order. In particular the mean conditional entropy of the selected set given its sum and $B$ is $o(K)$.

Both conclusions hold in mean and in probability.

## The entropy cost of revealing availability

For two laws $P,Q$ on a finite alphabet let $`I_q`$ be the information in the output on which law was used, with prior $q$ on $Q$. For $`0<t\le q<1`$,

~~~math
                     \frac{I_t}{t\ln(1/t)}
                          \le\frac{I_q}{q\ln(1/q)} .                \tag{4}
~~~

Indeed write $M=(1-q)P+qQ$, $`A=D_{\rm KL}(P\Vert M)`$, $`B'=D_{\rm KL}(Q\Vert M)`$, with divergences in bits. Differentiation gives $`I_q'=B'-A`$. Consequently the sign of the derivative of the ratio is the sign of

~~~math
                      q B'-(\ln(1/q)-1+q) A .
~~~

To prove nonnegativity compare the integrands against $M$ using $f(z)=z\ln z-z+1$. If $v=Q/M$ then $P/M=(1-qv)/(1-q)$. On $0\le v\le1/q$ the ratio $f((1-qv)/(1-q))/f(v)$, extended by continuity at $1$, is nondecreasing. In fact

~~~math
             f(1+w)=w^2\int_0^1\frac{1-s}{1+sw}\,ds
~~~

and the numerator integral increases with $v$ while the denominator integral decreases. At $v=1/q$ the ratio is $q/(\ln(1/q)-1+q)$, proving (4). The constant in (4) is sharp for general channels. For $P$ a point mass and $Q$ moving mass $\epsilon$ from that point to a new one, $`I_q\sim\epsilon q\log_2(1/q)`$ as $\epsilon\downarrow0$ for fixed $q$.

In any finite abelian group let $F(a,q)$ be the entropy of the sum on an independent Bernoulli $a$ mask with independent Bernoulli $q$ bits on the mask, conditional on the mask. If $`0<t\le q`$ and $t\ln(1/t)=a q\ln(1/q)$, then

~~~math
                             F(a,q)\ge F(1,t).                     \tag{5}
~~~

Replace the Bernoulli $t$ digits one by one. Given the already revealed flags and with the other digits as noise, keeping the old digit gains $`I_t`$ and using the new one gains $`a I_q`$, where $Q$ is the translate of the noise law $P$ by this position. Use (4). This argument allows arbitrary position values, including repetitions.

## From independent flags to the two fixed counts

Write $`U(j,h)=\mathbb E_B U_j(B)`$ and $U(0,0)=0$. Moving either parameter by one inside $0\le j\le h\le n$ costs $O(\ln(2n))$ bits. Indeed use a common uniform permutation of the positions and take the first $h$ as available. To increase $j$ by one add a uniform unselected position. To decrease $h$ by one at fixed $j$, replace the removed position if selected by a uniform unselected one in the smaller list. This gives the right law by symmetry. In both couplings the difference takes at most $(n+1)^2$ values, so the entropy difference is bounded by its entropy.

For $a=h/n$, $q=j/h$, the random counts of available and selected positions have means $h,j$ and standard deviations at most $\sqrt n$. Given the mask and the selected count, the selected set is uniform of that size. Conditioning on this count costs at most $`\log_2(n+1)`$ bits. The preceding Lipschitz bound thus gives

~~~math
           F(a,q)=U(j,h)+O(\sqrt n\ln(2n)),\qquad
           F(1,m/n)=U(\lfloor m\rfloor,n)+O(\sqrt n\ln(2n)).
~~~

The same estimate of order $\sqrt n\ln(2n)$ applies to the standard deviation of $`U_j(B)`$. In the exposure martingale of the ordered $h$-set, two choices of the next position have completions coupled by transposing those two labels. Under this coupling the two available sets differ by at most one swap, and using corresponding selected sets changes the sum by one fixed difference or zero.

For an integer $l\le n$ compare $U(l,n)$ to $`V_l`$. Generate independent positions, replacing each draw already used in the corrected list by a fresh uniform unused position. The corrected list is uniform without replacement. The expected number of replacements is $l(l-1)/(2n)$. The difference of sums is determined by the count vectors of removed and inserted labels. Each vector has entropy at most $O((l^2/n)\ln(en/l))$ by bounding each coordinate entropy by that of a geometric law of the same mean and applying concavity over coordinates. Thus

~~~math
                   |V_l-U(l,n)|\ll(l^2/n)\ln(en/l)                 \tag{6}
~~~

for $l\ge1$, with equality of the entropies for $l=0$. In particular this error is $o(K)$ for $l=O(K)$ here. The [all-prime estimate following (11)](from-one-increment-of-the-unlabelled-walk-to-the-full-binary-count.md#the-tauberian-direction) gives $K/n\gg(\ln\ln n/\ln n)^3$, so the previous fluctuation errors are $o(K)$ as well. Use (5) with $t=m/n$ for the lower bound in (1). For the upper bound discard the knowledge of the mask, obtaining entropy $U(j,n)$, and apply (6). The count of words gives the other upper bound.

## At and above the lowest possible early growth cost

Under $D\to0$ we have $L\to\infty$, $DL\ge(\ln2)/2-o(1)$ and $`K-1<V_K\le K`$ by the [Tauberian bounds](from-one-increment-of-the-unlabelled-walk-to-the-full-binary-count.md#the-tauberian-direction). Put $`L_h=\ln(h/K)`$. For (2) write $`u=\sqrt{DL L_h}`$. Then $u/(DL)\to\infty$ and $`u=o(L_h)`$, so $j=o(K)$ and $j\ln(h/j)\ge uK$. Testing $m'=uK/(2L)$ gives $m'\ln(n/m')=(1+o(1))uK/2$. Thus $m\ge m'$ and $DK/m\to0$. The tail estimate

~~~math
                1-\frac{V_{\lfloor m\rfloor}}{V_K}
                              \le \frac{D}{1-e^{-m/K}}
~~~

follows by charging every increment after $m$ at its minimum weight. This proves the first consequence.

For (3), set $`f_n(v)=V_{\lfloor vK/L\rfloor}/V_K`$ on fixed bounded intervals of $v\ge0$. Counting multisets gives $`\limsup f_n(v)\le f(v)=\min(1,v/\ln2)`$ pointwise. We have, for every fixed $R\ge\ln2$,

~~~math
    LD=\!L(1-e^{-1/K})\sum_{l=0}^{K-1} e^{-l/K}(1-V_l/V_K)
            \ \ge\ (1-o(1))\int_0^R(1-f_n(v))\,dv .
~~~

The limiting lower bound on the integral is $`\int_0^R(1-f(v))\,dv=(\ln2)/2`$. At equality $`f_n(v)\to f(v)`$ for every fixed $v>0$. In fact any deficit along a subsequence at $v$ gives a fixed positive deficit on a short interval immediately to its left by monotonicity and continuity of $f$, contradicting equality by Fatou's lemma.

For the prescribed $j$ in (3), $j\ln(h/j)\sim uK$ since $`\ln(K/j)=o(L_h)`$. Testing $(u\pm\epsilon)K/L$ shows $m\sim uK/L$. Thus (1) gives a lower bound $(f(u)-o(1))K$. Use $`V_j\le K`$ and $`\log_2\binom hj\le j\log_2(eh/j)`$ for the upper bound.

## Disjoint rows at the sparse transition

Use (2), or use (3) with $u=\ln2$. Take a fixed $k\ge2$, assume $2kh\le n$, and choose $2k$ uniformly random disjoint available masks of size $h$, in pairs $`B_i^+,B_i^-`$ for $1\le i\le k$. Put $`a_1=a_2=1`$, $`a_{i+2}=a_{i+1}+a_i`$. One may also prescribe integer shifts $`s_i`$ with

~~~math
                  \max_i |s_i|\,j\ln(h/j)=o(nK) .                  \tag{7}
~~~

In (3) these are arbitrary shifts of size $o(n)$. With probability tending to one there are a set $V$ with $`\log_2|V|=(1+o(1))K`$ and an initial word of exactly $j$ ones on each mask, zero elsewhere, having the following property.

On the two masks of row $i$ alone one can change the sum by **any** $`a_i x^{s_i} w`$ with $w\in V-V$, keeping exactly $j$ ones on each mask. Thus if $z$ is the initial sum,

~~~math
                 z+\sum_{i=1}^k a_i x^{s_i}(V-V)
                       \ \subseteq\ \Sigma_{2kj},                   \tag{8}
~~~

where $`\Sigma_l`$ is the set of binary sums of exactly $l$ distinct positions on the original word. All choices in (8) are independent. With all shifts zero this gives progressions centered at $z$ of $`2a_{k+2}-1`$ distinct terms at every nonzero step from $V-V$, by the [subset sums of Fibonacci coefficients](one-center-for-progression-boxes-in-arbitrary-sets-of-positions.md#independent-choices-of-local-directions).

To prove this, condition on the masks $\mathcal C$ and choose independent uniform $j$-subsets. Multiply the readings in each pair by $`x^{-s_i}`$, obtaining variables $`X_i^\pm`$. Each has $`\mathcal H(X_i^\pm\mid\mathcal C)=K+o(K)`$, with $\mathcal H$ in bits. For any $r\le3$ distinct variables, their sum has conditional entropy at most $K+o(K)$ as well. Indeed first use cyclic index shifts $`-s_i`$ modulo $n$ in place of ordinary shifts. Without conditioning on $\mathcal C$, the original selected labels in uniformly random order within each mask are uniform without replacement over the $rj$ slots. The correction argument in (6) still applies after any fixed permutation of the labels in each slot, since the uncorrected labels remain independent and uniform. The entropy is thus at most $`V_{rj}+o(K)\le K+o(K)`$, and revealing the masks can only decrease it. For the cost of restoring ordinary shifts, given $\mathcal C$ one need only disclose the selected indicators in the wraparound part of each mask. Their mean entropy costs at most

~~~math
          \sum_{\text{chosen masks}}\frac{|s_i|h}{n}\,h_2(j/h)
                \ll \max_i\frac{|s_i|}{n}\,j\ln(h/j)=o(K),
~~~

where $`h_2`$ is binary entropy. Here (7) implies $`\max_i |s_i|=o(n)`$.

The same upper bound applies to a difference $A-B$ of one variable and a sum of one or two others. Take a spare fourth variable $C$ and use

~~~math
       \mathcal H(A-B)\le
           \mathcal H(A+C)+\mathcal H(B+C)-\mathcal H(C)
~~~

conditionally on the masks. Indeed $A+C,B+C$ determine $A-B$, and their remaining conditional entropy is at least $\mathcal H(C)$ by additionally disclosing $A,B$.

Now record all $`X_i^++X_i^-`$, the difference $`X_2^+-X_1^+`$ and the $k-2$ recurrence errors $`X_i^+-X_{i-1}^+-X_{i-2}^+`$, calling the record $T$. The $2k$ variables are conditionally independent given the masks and are determined by $T$ and $`X_1^+`$. The $2k-1$ entropy bounds give

~~~math
               \mathcal H(X_1^+\mid \mathcal C,T)\ge K-o(K).
~~~

At each mask choice the corresponding mean entropy given the record is at most $`U_j(B_1^+)`$, whose mean is $K+o(K)$ and which is $K+o(K)$ in probability. Thus the nonnegative loss from the record is $o(K)$ in probability by Markov's inequality. For such masks fix a record on which the support of $`X_1^+`$ has at least $2^{K-o(K)}$ points. Take $V$ inside that support, truncating at $2^K$ if needed. Fix an initial realization. The scaled readings in row $i$ are affine functions of $`X_1^+`$ of slopes $`a_i,-a_i`$ on the record. Using a realization for $v\in V$ on the plus mask and for $v'\in V$ on the minus mask changes the unscaled row by $`a_i x^{s_i}(v-v')`$, as required.

In particular under $D\to0$ one can use the example $h$ after (2) and let $k\to\infty$ sufficiently slowly by diagonalization, with $2kh\le n$ and $2kj=o(K)$. This yields an unbounded number of independent choices from a common set of log size $(1-o(1))K$ in bits, while all the output words have the same weight $o(K)$. It remains open to exclude such simultaneous changes, or to show that $D$ is bounded away from zero.

## Every short polynomial multiplier at the lower endpoint

Suppose now $D\to0$ and $DL\to(\ln2)/2$. Put $`g=V_{K+1}-V_K`$ and let

~~~math
      Q\ge1,\qquad \ln Q=o(1/(g+1/K)),\qquad l=o(n),
~~~

with $Q,l$ integers and $l\ge0$. The allowed $Q$ include every fixed power of $n/K$ up to rounding. For $u=\ln2$ in (3), with probability tending to one the same $2k$ masks as in (8) work for **every** list of $k$ multipliers

~~~math
                 t_i=\sum_{|a|\le l} c_{ia}x^a,\qquad
            c_{ia}\in\mathbb Z,\quad \sum_{|a|\le l}|c_{ia}|\le Q .
~~~

More precisely (8) holds with $`a_i x^{s_i}`$ replaced by $`t_i`$, with the same exact weights and $`\log_2|V|=K+o(K)`$. The initial word and $V$ may depend on the list. The set $V$ can itself be taken from binary sums of weight at most $\lceil(\ln2)K/L\rceil$ on the interior positions $[l,n-l)$.

First, $gL\to0$. Indeed the sum defining $LD$ in the proof of (3), restricted to the indices $j\le K/L$, already contributes $(\ln2)/2+o(1)$ by the convergence of $`f_n`$. The terms with $K/2\le j\le3K/4$ therefore contribute $o(1)$. But $`V_K-V_j\ge(K-j)g`$ by concavity, so this contribution is $\gg Lg$.

Write $`\mathcal B_Q`$ for the sums of words with digits in $`[0,Q]_{\mathbb Z}`$ on all $n$ sites. We have

~~~math
                         \log_2|\mathcal B_Q|=K+o(K).               \tag{9}
~~~

For clarity we give the extension of the [one-step support bound](from-one-increment-of-the-unlabelled-walk-to-the-full-binary-count.md#doubling-the-count). Write $A=1+Kg$ and let $`P_m`$ here denote the law of the walk at a Poisson count of mean $16mK$. For dyadic integers $m\ge1$ the estimates (4)–(6) there give

~~~math
    \mathcal H(P_m)\le K+O\big(\ln(2K)+A\ln(2m)\big),
           \qquad \sum_{i\lt n} I_{1/2}(y_i;P_m)\ll n A/(mK),
~~~

where $`I_{1/2}`$ is the information on one added fair bit. By the [binomial smoothing bound (8)](from-the-variance-of-the-transition-to-the-full-count-of-sums.md#bounding-the-whole-support-from-one-increment), adding $a$ fair bits per site gives

~~~math
       \log_2|\mathcal B_Q|\le
             \mathcal H(P_m)+O\left(\frac{anA}{mK}+\frac{nQ^2}{a}\right).
~~~

Indeed the smoothed digits alone have entropy of their sum at most the entropy after adding independent $`P_m`$. The information term in the smoothing bound applies to any input digits in $`[0,Q]_{\mathbb Z}`$. Take $a=\lceil nQ^2/A\rceil$ and the least dyadic $m\ge (nQ/A)^2$. The two errors are $O(A)$ since $A\le K+1$. Also $A\ln(2m)=o(K)$ by $gL\to0$, $(A/K)\ln(K/A)\to0$ and the choice of $Q$. The binary lower bound (2) of the same one-step estimate finishes (9).

Consequently (3) holds also for the log count in bits of distinct $j$-subset sums on $B$, by the entropy lower bound and the two upper bounds (9) and $`\log_2\binom hj`$. In particular with high probability all the mask sumsets $`A_i^\pm`$ at $u=\ln2$ have log size $K+o(K)$ in bits. Let $`A_0`$ consist of the indicated interior sums of weight at most $\lceil(\ln2)K/L\rceil$. This too has log size $K+o(K)$. Indeed at $h=n$ the corresponding exact weight gives entropy $K+o(K)$ by (3). Disclosing all selected indicators outside the interior costs at most $`2l\,h_2(\lceil(\ln2)K/L\rceil/n)=o(K)`$, and the remaining sum lies in $`A_0`$.

Fix any qualifying masks and any list $`t_i`$. Let $\mathcal B$ be the sums with digits in $`[-Q-1,Q+1]_{\mathbb Z}`$, a translate of $`\mathcal B_{2Q+2}`$. For $`v\in A_0`$ we have $`A_i^\pm\mp t_i v\subseteq\mathcal B`$, since the interior leaves room for every shift and multiplication costs at most $Q$ per coefficient. Choose independent uniform shifts $`\eta_i^\pm`$ in $\mathcal B$. The expected number of $`v\in A_0`$ satisfying $`\eta_i^\pm\pm t_i v\in A_i^\pm`$ for every $i$ and both signs is

~~~math
                |A_0|\prod_{i,\pm}\frac{|A_i^\pm|}{|\mathcal B|}
                         =2^{K+o(K)} .
~~~

Use a choice attaining at least the mean and take these $v$ as $V$. Start with the same $v$ in all formulas for the row readings. Then switching to $v'$ and $v''$ independently in the plus and minus masks of row $i$ changes the reading by $`t_i(v'-v'')`$, preserving both weights. This proves the simultaneous assertion with no union bound over the lists.

As a further consequence, for each one of the masks with sparse sumset $`A_i^\pm`$, all of $`\mathcal B_Q`$ is covered by $2^{o(K)}$ translates of $`A_i^\pm-A_i^\pm`$. Take a maximal disjoint family of translates of $`A_i^\pm`$ by elements of $`\mathcal B_Q`$. They fit in $`\mathcal B_{Q+1}`$, so (9) bounds their number, and maximality gives the covering. In this sense a single sparse mask represents all the larger alphabets up to a correction of $o(K)$ bits. No bounded number of corrections is proved.
