# Recovering sparse subsets from many angular shifts

## An entropy inequality for every source

Let $\alpha$ be a nontorsion algebraic unit of log Mahler measure $H\to0$. Use natural logarithms and write $L=\ln(1/H)$. Assume that the [fourth moment of the contracting projection](a-large-progression-of-angular-shifts-from-additive-energy.md#statement) satisfies $\rho\ge L^{-4}$. Write $D$ for the degree. Let

~~~math
       D\le nH,\qquad d=\ln(nH/r)>0,\qquad
           (\ln L)^7=o(d),\qquad d=O(L).
~~~

Take $A$ with **any law** on the $r$-subsets of $[0,n)$. Define its sum $`Z=\sum_{i\in A}\alpha^i`$ and its entropy deficit $\mathcal D=\ln\binom nr-\mathsf H(A)$. Then

~~~math
 \boxed{\displaystyle
       \mathsf H(A\mid Z)\le
              \left(1+\frac{\max(L,d)}d\right)\mathcal D+o(rL) .}    \tag{1}
~~~

The error is uniform over the source law. In particular at $r/n=H^{1+b+o(1)}$ with any fixed $b>0$, the sum of a uniform subset determines all but $o(rL)$ nats of its $(1+b+o(1))rL$ nats of information. The assertion also holds on any set of positions of fixed positive density for the uniform law, since restriction costs $O(r)$ nats. This is an entropy estimate. It permits many subsets with exactly the same sum.

For the class sizes $`b_y`$ of $r$-subsets with sum $y$, put $\tau=d/(d+\max(L,d))$. We obtain

~~~math
 \boxed{\displaystyle
    0\le \ln\left(\frac{1}{\binom nr}\sum_y b_y^{1+\tau}\right)
                                       =o(rd).}                      \tag{2}
~~~

Indeed give each subset of sum $y$ probability proportional to $`b_y^\tau`$. The log on the left is then $\tau \mathsf H(A\mid Z)-\mathcal D$, since within each class the law is uniform. Use (1) and $\tau L\le d$. The upper estimate on the sum also applies after deleting positions. For a fixed positive density one can use the corresponding smaller binomial denominator at cost $O(r)=o(rd)$.

At all selected [dyadic minima](a-power-saving-and-local-ratios-for-equal-subset-sums.md#a-consequence-stated-in-the-prime-cycle) with this fourth moment condition, the lift has $H\sim s$, $D\le nH$ and preserves the classes exactly. Thus (1) and (2) hold in the prime cycle there. At fixed $`0<b\le1`$, (2) gives the same estimate for any fixed exponent less than $1+b/(1+b)$ and at least one. The identity $\ln\binom nr=r(L+d)+O(r)$ shows why an error $o(rd)$ matters even when $d=o(L)$.

## Giving each occurrence a random start

Take the [box of shifts](a-large-progression-of-angular-shifts-from-additive-energy.md) $\mathcal B$ and the selected roots after the [additional deletion](a-power-saving-from-several-angular-shifts.md#controlling-linear-combinations-of-the-shifts). Write $`B=|\mathcal B|`$, $h$ for the retained mass and $m$ for the distinguished shift. With an absolute constant in the error terms,

~~~math
     \ln B=L+o(L),\qquad \ln(H/h)=O((\ln L)^7),\qquad
         m+\max\mathcal B\le n\exp(O((\ln L)^7)).
~~~

For the last bound the selected mass lies in at most $D$ cells of mass at most $`\epsilon_0/m`$, so $`m/\epsilon_0\le D/h`$. Each generator times its length is at most $`m/\epsilon_0`$ by the choice of $m$, and there are $O((\ln L)^6)$ generators.

Independently for each $i\in A$ choose a uniform $p\in\mathcal B$ and write $j=i-p$. These are the offset and the start. Take $N$ consecutive starts beginning at $-\max\mathcal B$ and ending at or after $n-1$, extending minimally until $m\mid N$. Write $`K_j`$ for the counts of starts and $W$ for the whole table of pairs $(j,p)$, with no ordering of pairs. Then

~~~math
                  \mathsf H(W\mid Z)=\mathsf H(A\mid Z)+r\ln B .      \tag{3}
~~~

As reference law $`\mathbb P_0`$ take independent Poisson counts of mean $t/B$ on all the pairs, with $t=r/N$. In the actual table each pair is used at most once, since the sites of $A$ are distinct. Its reference probability is $e^{-r}(t/B)^r$. The relative entropy of the law of $W$ with respect to $`\mathbb P_0`$ is therefore

~~~math
    r+r\ln(N/r)-\mathsf H(A)=\mathcal D+O(r(1+(\ln L)^7))
                                      =\mathcal D+o(rd).              \tag{4}
~~~

We may extend both experiments by the same conditional laws of extra randomness without changing (4).

## One reading which detects a whole box

There is a real additive functional $f$ on $\mathbb Z[\alpha]$ with $`v_i=f(\alpha^i)`$ satisfying

~~~math
        v_p=1+o(1)\quad(p\in\mathcal B),\qquad
                  \sum_{i\ge0} v_i^2\ll 1/h.                         \tag{5}
~~~

To see this use the [grid operators](a-power-saving-from-several-angular-shifts.md#the-operators-and-their-adjoints). Denote the operator there by $T$, the residue vectors by $`u_s`$ and put $\mu=mh$. The additive vector reading of $\alpha^i$ is $`e^{-(i/m)T}u_s`$ for $i\equiv s\bmod m$. Pair it with $`w=u_0/2`$, since $`\|u_0\|^2=2`$. For any offset the reading is $`e^{T(\ell)}u_0`$ in the notation for the commuting shift operators there, with $`\|T(\ell)\|\ll(\ln L)^6e^{-L^{3/5}}`$. This gives the first part.

For $`g_s(x)=\langle w,e^{-xT}u_s\rangle`$, the identity $`T+T^*=\mu\mathbb E_s u_su_s^*`$ gives

~~~math
    \mathbb E_s\int_0^\infty |g_s(x)|^2 dx=\|w\|^2/\mu,\qquad
    \mathbb E_s\int_0^\infty |g_s'(x)|^2 dx=\|T^*w\|^2/\mu .
~~~

Indeed integrate the negative derivative of $`e^{-xT}e^{-xT^*}`$ and then replace $w$ by $`-T^*w`$. The squared maximum on a unit interval is at most twice the integral of $`|g_s|^2+|g_s'|^2`$ there by the fundamental theorem of calculus and Cauchy–Schwarz. Sum over intervals and residues and use $`\|T\|=O(1)`$ to prove (5).

## Detecting likely starts with a noisy measurement of the past

At each start $j$, decompose the observable real number $f(\alpha^{-j} Z)$ into contributions from starts strictly before $j$, at $j$, and strictly after $j$,

~~~math
              f(\alpha^{-j} Z)=P_j+C_j+F_j.
~~~

Thus $`C_j\ge(1-o(1))K_j`$ by (5). The possibly very large negative-index readings occur only in $`P_j`$.

Sample every occurrence independently with probability $\eta=L^{-2}$ and disclose the multiset $R$ of its sampled pairs. The cost is $O(r/L)$ nats. Indeed the count has entropy at most $r$ times the entropy of one sampling bit. Given a count $l$, at most $\binom{NB}l$ subsets of pairs are possible. Concavity bounds the mean log by $r\eta\ln(\mathrm e NB/(r\eta))=O(r/L)$. Use the same independent sampling per occurrence under the reference law.

Let $`\widetilde F_j`$ be $1/\eta$ times the contribution of sampled starts strictly after $j$. Define $`\widetilde C_j`$ in the same way at $j$. Given any fixed table, independence and (5) imply

~~~math
  \sum_j\mathbb E\!\left[(F_j-\widetilde F_j)^2+
                   (C_j-\widetilde C_j)^2\mid W\right]\ll rV,
                         \qquad V=\frac1{\eta h}.                    \tag{6}
~~~

Each occurrence at $(k,p)$ contributes at most $`\eta^{-1}\sum_{j\le k}v_{k+p-j}^2\le O(V)`$, even when the true positions are strongly correlated.

Now give noisy past readings $`Y_j=P_j+G_j`$, with independent centered real Gaussians of variance $V$, independent of all previous randomness. These cost little information once $Z,R$ are available,

~~~math
                I(W;Y\mid Z,R)\ll r.                                 \tag{7}
~~~

Indeed compare the conditional Gaussian law given $W,Z,R$ with a Gaussian of the same covariance and means $`f(\alpha^{-j}Z)-\widetilde C_j-\widetilde F_j`$ determined by $Z,R$. The mean relative entropy upper bounds the conditional mutual information by the chain rule. It is bounded by the sum in (6) divided by $V$, using $(a+b)^2\le2(a^2+b^2)$.

In increasing order of starts, predict $`P_j`$ by an independent draw $`\widehat P_j`$ from its conditional distribution given $`Y_{<j}`$ alone. This uses extra independent uniform seeds, denoted by $U$, which cost no information. The drawing functions use the actual source law and stay fixed in the reference experiment. We claim

~~~math
                \sum_j\Pr(|P_j-\widehat P_j|>1/8)\ll VrL .            \tag{8}
~~~

Indeed, given the earlier noisy readings, two independent draws $x,x'$ of the past contribution give normal laws of means $x,x'$ and variance $V$. When $`|x-x'|>1/8`$ their total variation distance is at least $c/\sqrt V$ by testing the half-line from their midpoint. By the triangle inequality through the mixture law and Pinsker's inequality the conditional expectation of the squared distance is at most a constant times the conditional mutual information of $`P_j`$ with $`Y_j`$ at these earlier readings. Integrating and summing gives (8), since the chain rule gives total information $I(W;Y)\le\mathsf H(W)\ll rL$.

A start is flagged if

~~~math
          f(\alpha^{-j} Z)-\widehat P_j-\widetilde F_j>1/2 .
~~~

All flags are known from $Z,R,Y,U$. Define the two error indicators

~~~math
   E^-_j=\mathbf1_{\{|P_j-\widehat P_j|>1/8\}},\qquad
   E^+_j=\mathbf1_{\{|F_j-\widetilde F_j|>1/8\}} .
~~~

Outside the error sites the flag equals $`\mathbf1_{\{K_j>0\}}`$. By (6), (8) and $\ln(H/h)=O((\ln L)^7)$ the expected number of flags, and also each expected error count, are at most

~~~math
                     r H^{-1}\exp(O((\ln L)^7)).                     \tag{9}
~~~

Crucially, the first error indicator is determined by the table at **earlier** starts and independent seeds and noises. The second uses only the table and sampling at **later** starts. This permits two different applications of (4).

## Entropy cost of a failed separation or a missed flag

Apply the [moving covariance rule](a-power-saving-from-several-angular-shifts.md#processing-the-starts) after translating the interval of starts to zero, using decreasing starts within each time as well. The proof there permits any fixed order within a time. Let $`D_j`$ indicate that the test for a first occurrence would fail, computed before looking at $`K_j`$. It depends only on the later counts. By monotonicity a test that already fails still fails after all updates at its time. Equations (8) and (10) of that proof give, deterministically under our law,

~~~math
                    \sum_j D_j\le r H^{-1}\exp(O((\ln L)^7)).
~~~

Define counts $`X_+,X_-`$ by

~~~math
 X_+=\sum_j \left(K_j-\mathbf1_{\{K_j>0,\ D_j=E^+_j=0\}}\right),
                 \qquad X_-=\sum_j K_j E^-_j.
~~~

The number of unselected occurrences in the covariance rule is at most $`X_+`$. This allows every occurrence after the first at a repeated start to go unselected. We claim

~~~math
                 d\,\mathbb E X_\pm\le\mathcal D+o(rd).               \tag{10}
~~~

Use $`\omega=d-C_0(\ln L)^7`$ for a sufficiently large absolute constant $`C_0`$, so $\omega/d\to1$. In decreasing order of starts let $`B_j`$ be the indicator of $`D_j=1`$ or $`E_j^+=1`$. Under the reference law the still unseen $`K_j`$ is Poisson of mean $t$, independent of the information used for $`B_j`$. Conditional on this information the log exponential moment at $\omega$ of the summand of $`X_+`$ is at most

~~~math
                         t e^\omega B_j + C t^2 e^\omega .
~~~

For $`B_j=1`$ use the Poisson moment formula. Otherwise only $`(K_j-1)_+`$ is counted, and the increase above one in the moment is at most $`\sum_{k\ge2}t^k e^{(k-1)\omega}/k!\ll t^2 e^\omega`$, since $te^\omega\le H$. Iteration shows that the reference mean of

~~~math
                \exp\left(\omega X_+-te^\omega\sum_j B_j
                                             -CNt^2 e^\omega\right)
~~~

is at most one. In increasing order the same argument works with $`X_-`$ and $`B_j=E^-_j`$, using independent seeds and past Gaussian noises. The relative entropy inequality bounds the actual expectation of either exponent by (4). By (9) and the bound on $`\sum_j D_j`$, the expected compensation is $O(r)$ because $`te^\omega\le H\exp(-C_0(\ln L)^7)`$. Since $`X_\pm\le r`$ and $d-\omega=o(d)$, this proves (10). Each inequality uses the full entropy deficit.

## Counting the hidden offsets only once

Let $`U_0`$ be the number of occurrences left unselected by the covariance rule. Given the count vector $K$, assign the offsets independently and uniformly in $\mathcal B$ as a counting experiment. For any target, the probability of hitting it is at most $`(C/B)^{r-U_0}`$ by the [Gaussian comparison (9)](a-power-saving-from-several-angular-shifts.md#processing-the-starts) for the selected sum and independent addition of the unselected terms. Thus there are at most $`C^r B^{U_0}`$ ordered lists of offsets giving any particular $Z$. The number of possible tables is no larger. This proves

~~~math
              \mathsf H(W\mid K,Z)\le O(r)+(\ln B)\mathbb E U_0.     \tag{11}
~~~

The auxiliary counting experiment makes no independence assumption on the actual offsets conditional on $K$.

To count starts, put
$`B_* = rH^{-1}\exp(C_1(\ln L)^7)`$ with $`C_1`$ sufficiently large for (9) and the deterministic bound for $`D_j`$. Given $Z,R,Y,U$, read the counts in decreasing order. At $j$ put $`a=r/B_*`$ if $`D_j=1`$ or the site is flagged, and $a=r/N$ otherwise. Generate the indicator of positive count with probability $a/(1+a)$. After a positive indication, generate the excess above one by a geometric law on nonnegative integers of mean $`r/B_*`$. These probabilities form a reference law for the count vector since $`D_j`$ uses only counts already read.

The log cost of the indicator is $\ln(1+a)$ plus $\ln(1/a)$ when positive. The first terms cost $O(r)$ in total in expectation by the choice of $`B_*`$. The log cost of an excess $k$ is $`\ln(1+r/B_*)+k\ln(1+B_*/r)`$, with at most $r$ such normalizing terms. Thus the total expected cost is at most $`r(L+O((\ln L)^7))+d\,\mathbb E M_1`$, where $`M_1`$ counts unflagged occupied starts with $`D_j=0`$. Each such start pays the additional $d$ only once. We have

~~~math
                         U_0+M_1\le X_++X_- .                         \tag{12}
~~~

Indeed if $`D_j=1`$ the full count is included in $`X_+`$ and that site contributes nothing to $`M_1`$. Otherwise the first occurrence is always selected. The excess is included in $`X_+`$ and an unflagged first occurrence forces one of the two errors, which pays for the additional one.

Since conditional entropy is bounded by expected log cost under any such law, using (7) and the entropy bound on $R$ gives

~~~math
      \mathsf H(K\mid Z)\le rL+d\,\mathbb E M_1+o(rL).
~~~

Combine (3) and (11), using $\ln B=L+o(L)$, to get

~~~math
 \begin{aligned}
      \mathsf H(A\mid Z)
        &\le L\mathbb E U_0+d\,\mathbb E M_1+o(rL)
        \\ &\le \max(L,d)\mathbb E X_+ + d\,\mathbb E X_- + o(rL).
 \end{aligned}
~~~

Here $`U_0\le X_+`$ and (12) are used together. Now (10) proves (1).

For $`0<d/L\to b<1`$, reaching the coefficient $1/b$ in (1) would allow the power $1+b$ in (2) up to a vanishing error in the exponent. The extra one in (1) comes from comparing the two orders separately in (10). The other open step for this method is removing the fourth moment condition. Neither (1) nor (2) supplies a uniform positive lower bound for $H$.
