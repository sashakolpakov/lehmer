# Moving each prescribed sign by at most one at one exact size

Choose a set of positions, then prescribe one sign per position. One can move each sign one step to the right or leave it alone. **Every sign must be used.** We ask for a zero sum, with the signs on the moved and stationary sites separately balanced.

If uniform exponential growth fails, the probability of this event has exponential rate zero at a single specified size, with every gap close to the average from below. The statement even allows an arbitrary rule at each site for whether moving a sign also reverses it. All the rules may be chosen after the positions are given and before the signs are drawn.

## A question about the cyclic group

For an odd prime $p$, set $n=\lceil\log_2 p\rceil$ and suppose $x\in\mathbb F_p^\times$ has order at least $n$. Write

~~~math
  b=\left\lceil\log_2\#\left\{\sum_{i=0}^{n-1} a_i x^i\bmod p:
                                     a_i\in\{0,1\}\right\}\right\rceil,
       \qquad l=2\lceil b/2\rceil .
~~~

Fix $0<\delta<1$. Choose a uniform $l$-set $K\subset[0,n)$ whose successive gaps, including the wraparound gap, are greater than $g=\lfloor(1-\delta)n/l\rfloor$. The exponents themselves do not wrap. We will ensure even the shifted positions can stay in $[0,n)$.

Choose a rule $`\omega_i\in\{\pm1\}`$ for each $i\in K$, and draw independent fair signs $\sigma_i$. We seek $`u_i\in\{0,1\}`$ such that $i+u_i<n$ for all $i$ and

~~~math
 \boxed{\displaystyle
      \sum_{i\in K}\sigma_i\omega_i^{u_i}x^{i+u_i}=0\bmod p,
      \qquad \sum_{u_i=0}\sigma_i=\sum_{u_i=1}\omega_i\sigma_i=0 .}  \tag{1}
~~~

The last two sums are over the integers.

**Theorem.** If there is no uniform exponential growth, there is a sequence of inputs with $l\to\infty$, $l/n\to0$, on which for each fixed $\delta$ there is a family of centre sets $K$ of relative size at least $e^{-o(l)}$ such that **for every rule** $\omega$,

~~~math
              \Pr_\sigma\{\text{(1) is soluble}\mid K,\omega\}
                                \ge e^{-o(l)}.                      \tag{2}
~~~

In particular one can take $\omega_i=1$ everywhere. For this case it makes no difference to the exponential rate if we draw a uniform balanced sign word, since balance is necessary in (1) and has probability at least $1/(l+1)$. The result also holds with line spacing in the sampling law.

A positive result would follow from an exponential upper bound for the joint success probability over $K,\sigma$, for example with $\delta=1/100$ and all $\omega_i=1$, uniformly for sufficiently large $b$ and sufficiently small $b/n$. Even a rule chosen separately for each $K$ to minimize its success probability would suffice. Such an upper bound remains open. The [random two-sign experiment](choosing-between-two-prescribed-signs-at-the-binary-threshold.md#the-experiment) gives higher probability when a small fraction of sites may use both offers or neither.

## Counting a family with all projections controlled

An intrinsic description uses the pairs $(u,e)$ of move bits and **actual** signs. The equations in (1) on such a pair read $\sum_i e_i x^{i+u_i}=0$ with separate balances for the two move classes. The initial sign word under rule $\omega$ is the projection

~~~math
               \Pi_\omega(u,e)_i=e_i\omega_i^{u_i}.
~~~

For the sets in (2) we construct a single family $\mathcal R_K$ of valid pairs such that

~~~math
       |\mathcal R_K|\ge 2^l e^{-o(l)},\qquad
       \max_{\omega,\sigma}|\mathcal R_K\cap\Pi_\omega^{-1}(\sigma)|
                                      \le e^{o(l)}.                  \tag{3}
~~~

Dividing proves (2). No union bound over rules is taken.

## The finite blocks

Use [units with small log measure and the subsequent prime reductions](balanced-equal-sums-with-all-gaps-near-the-packing-limit.md#taking-the-final-primes). At the units write $H=\ln M(\beta)\to0$ and choose an auxiliary width $N$ with $d\ln(6N)=o(NH)$. Fix $0<\delta'<1$ and first take fixed $(1-\delta')\ln2<\rho<\ln2$. Put

~~~math
            k=\lceil NH/\rho\rceil,\qquad
            h=\left\lceil(1-\delta')\ln2/H\right\rceil .
~~~

Take uniform $k$-sets of centres on $[0,N)$ with successive differences greater than $h+2$. This leaves fixed positive slack in the packing bound at the fixed $\rho$. Let $L_k$ be their count.

By the [near-full return count (3)](balanced-equal-sums-with-all-gaps-near-the-packing-limit.md#the-experiment-at-a-unit), at almost every sample the following holds for fixed arbitrarily small $\eta,\xi>0$. There are at least

~~~math
                        \exp((2\ln2-\rho-\xi)k)
~~~

returns of sum zero at $\beta$ with total sign zero using one signed offer at each of at least $(1-\eta)k$ centres and none elsewhere. For the same samples, by [the largest atom with polynomial multipliers](the-largest-atom-after-choosing-local-polynomial-multipliers.md#every-prescription-on-neighbouring-powers), for every subset of $s$ active centres and every prescription of both signs there, the number of choices giving a fixed target is at most

~~~math
                      \exp\big(s(\ln2-NH/k)+\xi k\big).             \tag{4}
~~~

Indeed the multipliers after subtracting the second offers are $\pm1\pm T$, with nonzero constant term. Use the bound (1) there with independent fair bits at the active sites and point masses elsewhere, noting $NH/k\le\rho<\ln2$. The simultaneous assertion for all prescriptions in (4) is important.

Let $\rho$ approach $\ln2$ from below and $\eta,\xi$ tend to zero sufficiently slowly by diagonal selection. For each good sample, fix the active subset and the actual sign total $a$ among the stationary centres by keeping a most frequent pair of choices. The number of possibilities is at most $(2k+1)\sum_{j\le\eta k}\binom kj=e^{o(k)}$. Thus on this subset of size $s$ there are at least $2^s e^{-o(k)}$ return pairs. They have move-class sign totals $(a,-a)$ and by (4) at most $e^{o(k)}$ give any one projection under any rule.

Group these samples by $(s,a)$, again at polynomial cost. Drop the inactive centres. The resulting family of distinct $s$-sets has size $A_s$ at least

~~~math
                    \frac{L_k e^{-o(k)}}{\binom N{k-s}} .
~~~

A given $s$-set has at most the denominator's number of possible extensions. Keep just one originating sample for each set and its family of return pairs. Here $s$ is even by sign balance. Reversing all signs gives the same estimates with the opposite totals on the same sets.

With $w=N+1+h$, we can ensure

~~~math
       \frac{s}{w}>\frac H{\ln2},\qquad
       \frac{\ln A_s}{s}\ge 1+\ln(\delta'\ln2/H)-o(1).               \tag{5}
~~~

For the first inequality use $s\ge(1-\eta)k$ and choose $\eta$ sufficiently small at each fixed $\rho$ before increasing $\rho$. For the second use $L_k=\binom{N-(h+2)(k-1)}{k}$ and Stirling. The log per centre is $1+\ln(N/k)+\ln(1-(h+2)k/N)+o(1)$. For $v=(k-s)/k$ the log of the denominator per centre is at most $v(1+\ln(N/k))+v\ln(1/v)$. The unbounded term $\ln(N/k)$ therefore has precisely its required coefficient after division by $s$. Also $H(N/k-h-2)\to\delta'\ln2$ along the diagonal.

## Exact size and separate balances

Freeze these blocks at a single unit. Use a return on one $s$-set and take its **actual shifted positions** as new centres, all stationary. They have gaps at least $h$ and lie in $[0,N]$. This gives a fixed balanced block of size $s$. There is also a fixed all-stationary block of size $2s-2$ in width $2w$. Translate a copy of that signing so the first site of the copy coincides with the last original site. Reverse the signs in the copy if necessary to cancel there and remove both terms. Only that site was common, each translated sum is zero, and the new gap is at least $2h$.

For every sufficiently large even $l$ write

~~~math
                  l=q s+t(2s-2),\qquad 0\le t\lt s/2,\quad q\ge0 ,
~~~

possible by solving the congruence modulo $s$. Use $t$ fixed double blocks and, if $q$ is odd, one fixed single block. In the remaining even number $q'$ of single blocks choose the centre sets independently among the $A_s$ choices. In half of them use the families with totals $(a,-a)$ and in the other half those with totals $(-a,a)$. All choices now give zero sum at the unit and both balances exactly zero.

The width used is $(q+2t)w\le lw/s+O(sw)$. It fits inside $[0,n)$ eventually whenever at this unit $l\to\infty$ and $\limsup l/n\le H/\ln2$, by the strict inequality in (5). All blocks leave at least $h$ empty positions at their right ends even after moving, so the gaps across block boundaries and around the ambient circle are protected. Distinct centre choices are recovered by restricting to the blocks. The return families multiply and for any prescribed projection the projection counts multiply as well. The fixed correction blocks use a bounded number of sites at this unit and carry one pair each. Thus the log number of distinct centre sets per site is at least $(\ln A_s)/s-o_n(1)$, with the bounds (3) up to the finite block errors per site and terms tending to zero as $n$ grows at this unit.

Finally take the [long reductions](balanced-equal-sums-with-all-gaps-near-the-packing-limit.md#taking-the-final-primes). They have unbounded bit length at each unit, $\limsup_n l/n\le H/\ln2$ there and $l\sim nH/\ln2$ along suitably late choices across units. Every identity constructed at the unit reduces at the prime. Prepare the blocks for successively more rational $\delta'$ by diagonal choice as in that reduction, and take the final primes sufficiently large for all the prepared blocks.

For any fixed $\delta>\delta'$ we have $h>g$ eventually. The log number of allowed centre sets per site is $1+\ln(\delta\ln2/H)+o(1)$ by the [line and circle spacing counts](balanced-equal-sums-with-all-gaps-near-the-packing-limit.md#a-single-coefficient-in-the-prime-cycle). Comparing with (5) gives loss at most $\ln(\delta/\delta')+o(1)$ in the log per site. Taking rational $\delta'$ up to $\delta$ makes the loss tend to zero. Equivalently, for every fixed tolerance one can first fix such a $\delta'$ and then use all sufficiently late inputs. This proves (3) on the asserted fraction of samples.

## A single generating function at one

There is an exact analytic formulation with finite rational coefficients. Fix $\delta=1/100$. For every even $l\ge2$, run over the inputs $p,x$ giving that exact $l$ and admitting the required centre sets, with $n>l$. Let $s(p,x)$ be the probability of (1) over $K,\sigma$ with $\omega_i=1$. Alternatively take the average over $K$ of the **minimum** conditional probability over the rules. Either convention works throughout. Set

~~~math
       a_l=\max_{p,x}\ (1-l/n)^l\,s(p,x),\qquad
              G(z)=\sum_{l\ge2,\ l\ {\rm even}} a_l z^l ,
~~~

with an empty maximum equal to zero. Each coefficient involves only finite sets. The $n$ singleton sums are distinct and nonzero, so $n+1\le2^b\le2^l$ and $p<2^{2^l}$. This is a finiteness statement with no claim of computational efficiency. The factor $(1-l/n)^l$ suppresses dense inputs without choosing a cutoff.

Then

~~~math
       \boxed{\displaystyle
          \text{Uniform exponential growth}
                 \quad\Longleftrightarrow\quad
              G\text{ extends holomorphically across }z=1 .}       \tag{6}
~~~

Indeed uniform growth gives $l/n\ge c>0$ at all sufficiently large inputs, so the radius is strictly larger than one. Conversely under failure the theorem gives $a_l^{1/l}\to1$ along a subsequence of even sizes, so the radius is one. Positivity forces a singularity at one. To see the last point directly, an extension would give for some $C,R>0$ the Taylor bounds

~~~math
      \sum_{l\ge j}\binom lj a_l
          =\lim_{r\uparrow1}\frac{G^{(j)}(r)}{j!}
          \le C R^{-j}\qquad (j\ge0),
~~~

where odd coefficients and $a_0$ are zero and equality uses monotone convergence. Multiplying by $t^j$ and summing gives $\sum_l a_l(1+t)^l<\infty$ for $0<t<R$, impossible at radius one. Conversely these bounds on the binomial moments would themselves suffice for growth.

This also separates two analytic issues. Recovering a prescribed coefficient from information on a generating function is the Tauberian direction. Here the passage to one exact size used positivity, a multiplicity estimate and joining blocks to fill the possible even sizes. Knowing only a finite Abel limit of $G(r)$ as $r\uparrow1$ would not give (6). For example $a_{2j}=1/j^2$ has a finite sum and radius one. Even finiteness of every individual binomial moment would be insufficient, as shown by $a_{2j}=2^{-\lfloor\sqrt j\rfloor}$. The joint bound in $j$ above remains open for the cyclic coefficients.
