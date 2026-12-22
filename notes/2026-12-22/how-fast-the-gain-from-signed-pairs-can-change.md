# How fast the gain from signed pairs can change

Start with the [ordinary and signed pair experiment](the-first-drop-after-replacing-single-powers-by-signed-pairs.md#one-experiment-in-the-prime-cycle). We bound how far its derivative can move by a change of the ordinary information alone. This gives an absolute bound on the cumulative variation over all logarithmic scales. For powers at a unit we also get a nearly linear modulus at each scale.

## The two sample counts

Use any list of $n$ elements of a finite abelian group. An ordinary weight $O$ is one uniform entry. A paired weight $P$ is $a+\sigma b$ for two independent uniform entries and a fair independent sign. Give each weight a single independent fair bit and reveal the weights. Use independent Poisson counts of ordinary and paired weights of means $(1-s)M,sM$, respectively. All draws use replacement. Write $G(s,M)$ for the mean entropy in bits of the sum at fixed lists and put

~~~math
 L_s(M)=\frac{\partial_s G(s,M)}M,\qquad
 B(t,M)=\frac{G(t,M)-G(0,M)}{tM}
       =\frac1t\int_0^t L_s(M)\,ds .
~~~

No crossing condition is required. Write $j(k)$ for the mean information from adding a fresh ordinary bit to $k$ ordinary ones, always giving the observer all directions. It decreases weakly in $k$ by data processing and takes values in $[0,1]$. Put $`J(M)=\mathbb E j(\mathop{\mathrm{Pois}}(M))`$.

For $`0<t\le1/2`$ let $K$ have Poisson law of mean $M$, let $`K_-`$ have Poisson law of mean $(1-t)M$, and set $`K_+=K+\mathop{\mathrm{Bin}}(K,t)`$ using a conditional binomial draw. Define

~~~math
 \mathcal D_t(M)=
  \sum_{i=0}^1\mathbb E\big[j(K_-+i)-j(K_++i)\big].
~~~

We prove the finite bounds

~~~math
 \boxed{\displaystyle
 \sup_{0\le s\le t}|L_s(M)-L_0(M)|\le\mathcal D_t(M),\qquad
 \int_0^\infty\mathcal D_t(M)\frac{dM}{M}
       \le 2\left(-\ln(1-t)+t\right).}                                \tag{1}
~~~

Even the total variation satisfies

~~~math
 \boxed{\displaystyle
 \int_0^\infty\int_0^t|\partial_s L_s(M)|\,ds\,\frac{dM}{M}
                    \le 4\ln\frac1{1-t}.}                            \tag{2}
~~~

Thus at any $M$ where the average gain drops below its initial value by $\gamma>0$ for some fraction at most $t$, we have $`\mathcal D_t(M)\ge\gamma`$. The logarithmic measure of such scales is at most $2(-\ln(1-t)+t)/\gamma$.

## Revealing and hiding the parity

For fixed noise $Z$ from the lists let $`I_C`$ denote the information about a fresh bit in a random direction of type $C=O,P$ after adding its contribution to $Z$, averaged over the direction. Denote by $`I_O^{+O}`$ the same ordinary information when the noise includes one more ordinary weight with its own bit. In each experiment the direction is known and the bit is hidden. For independent ordinary directions $a,b$ and independent fair bits $X,Y$ let $`I_{\rm xor}`$ be the information about $X\mathbin{\rm xor}Y$ in $Z+aX+bY$, given the directions. The two fresh bits jointly supply information $`I_O+I_O^{+O}`$ by revealing one bit first. Conditional on parity, only one fair bit remains, in direction $a+b$ or $a-b$ up to a known translation. Hence

~~~math
         I_P=I_O+I_O^{+O}-I_{\rm xor},\qquad
         L_s(M)=\mathbb E[I_O^{+O}-I_{\rm xor}].                      \tag{3}
~~~

For the second identity differentiate the two Poisson means. Each mean derivative gives the increment from adding its weight, so $`L_s=\mathbb E[I_P-I_O]`$. The series and their derivatives converge locally absolutely by the bound on entropy by the number of bits. At zero use right derivatives.

For any fixed fresh test, adding an independent paired weight decreases its information by at most the loss from adding two independent ordinary weights. Indeed take the latter two bits, and reveal their parity. This can only increase the information in the test because the parity is independent of the test. After revealing the parity we obtain precisely the paired noise, averaging over signs. The argument works also for a test about the xor of fresh bits.

For $s\in[0,t]$, discard all pair noise and thin the ordinary draws to mean $(1-t)M$ to obtain an upper bound for each of the two informations on the right of (3). To obtain a lower bound hide every noise parity, giving a count of law $`K+\mathop{\mathrm{Bin}}(K,s)`$, then increase $s$ in this count to $t$. Thus both terms lie between their values at the two ordinary count laws $`K_+,K_-`$. Couple $`K_-\le K\le K_+`$ using the same sequence of ordinary weights. On either count interval each information loss is at most the joint loss for both fresh bits. For $`I_O^{+O}`$ this follows from the joint formula $`I_O+I_O^{+O}`$, and for $`I_{\rm xor}`$ it follows by the chain rule since the residual information given the parity also decreases on adding noise.

At $s=0$ the count law is $K$. In either sign of $`L_s-L_0`$, one drop is bounded by the loss on $`K_-`$ to $K$, and the other by the loss on $K$ to $`K_+`$. Each is bounded by the joint loss on its own interval. Adding these joint losses gives exactly $`\mathcal D_t`$ and proves the first bound in (1).

To integrate it, take either $j(k+i)$ and decompose this decreasing sequence into a constant and nonnegative multiples of $`1_{\{k\le r\}}`$, $r\ge0$, of total weight at most one. For a single step the integral of the loss on $`K_-`$ to $K$ is $-\ln(1-t)$, by the change of variable in the Poisson cumulative probability, with limits one and zero. The loss on $K$ to $`K_+`$ integrates to

~~~math
 \begin{aligned}
 \sum_{k=1}^r\frac{\Pr(k+\mathop{\mathrm{Bin}}(k,t)>r)}k
 &= [z^r]\frac{\ln(1+tz)}{1-z}
   =\sum_{k=1}^r\frac{(-1)^{k+1}t^k}{k}\le t .
 \end{aligned}
~~~

Indeed the Poisson mass of $k\ge1$ integrates to $1/k$ against $dM/M$. Summing the tail polynomials over $r$ gives the difference of the two logarithmic series in $z$ and $z(1-t+tz)$ divided by $1-z$, and $1-z(1-t+tz)=(1-z)(1+tz)$. This proves (1).

## Total variation in the pair fraction

At parameters $s,M$ write $`D_{C,E}`$ for the mean decrease of $`I_C`$ after one additional weight of type $E$, and use a superscript $+O$ when the background noise already has one extra ordinary weight. All these losses are nonnegative. The parity comparison gives

~~~math
       D_{C,P}\le D_{C,O}+D_{C,O}^{+O}.
~~~

For $`U_C(s,M)=\mathbb E I_C`$ we have

~~~math
 \partial_s U_C=M(D_{C,O}-D_{C,P}),\qquad
 -\partial_M U_C=(1-s)D_{C,O}+sD_{C,P}.
~~~

Thus $`|\partial_s U_C|\le M(D_{C,O}+D_{C,O}^{+O})`$. The second identity, also applied with the one extra ordinary weight, bounds the $dM$ integral of each term in parentheses by $1/(1-s)$, since the corresponding information lies in $[0,1]$. Apply this to both $C=P,O$ and integrate $s$ to prove (2).

## The ordinary derivative on successive intervals

Now take the first $n$ powers of a nontorsion algebraic unit of degree $d$ and log measure $H\le1/1000$, or their reductions at an $n$-bit prime when $`d\ln(20n)+nH<(n-1)\ln2`$. For the native sums the preceding arguments work without change, since each fixed list has finite support. Put

~~~math
      D=d\ln(2d),\qquad R_t=\ln(2+1/(tD)).
~~~

Uniformly for $`0<M\le n/4`$ and $`0<t\le1/2`$,

~~~math
 \boxed{\displaystyle
 \begin{aligned}
 -M J'(M)&\ll d\ln(2d+2M)\ln(2+M/D^2),
 \\ J((1-t)M)-J((1+t)M)
     &\ll t d R_t\big(\ln(2d)+R_t\big).
 \end{aligned}}                                                     \tag{4}
~~~

The first estimate also holds through $M\le 3n/8$. For small $tD$ the second gives a modulus almost linear in $tD$, improving the square root dependence from optimizing the single stopping scale in the [short-interval estimate (7a)](localization-of-the-posterior-for-ordinary-powers.md#a-larger-range-for-the-added-edges-on-powers).

For an interval $I$ of $N$ positions use independent Poisson counts of mean $q$ per site, with $`0<q\le3/8`$. Write $`G_I(q)`$ for mean entropy, $`J_I(q)=G_I'(q)/N`$ and $K=Nq$. At the whole interval $`J_I(q)=J(nq)`$. Bisect $I$ into $`I_1,I_2`$ using either rounding when $N\ge2$, and put

~~~math
 h_I(q)=\sum_{a=1}^2\frac{|I_a|}{N}J_{I_a}(q)-J_I(q).
~~~

The [cut derivative (5)](localization-of-the-posterior-for-ordinary-powers.md#smoothing-the-loss-at-one-position) proves, up to $q=1/2$,

~~~math
 h_I(q)=\sum_{k\ge0}c_k e^{-K}\frac{K^k}{k!},
 \qquad c_k\ge0,\qquad
 h_I(q)\ll \frac{d\ln(2d+2K)}{\sqrt K}.
~~~

Indeed at a fixed list the information at a test site can only decrease on adding the opposite side, and the conditional law of the list given its count is independent of $q$. For $K\ge1$ it follows that

~~~math
                   |qh_I'(q)|\ll d\ln(2d+2K).                       \tag{5}
~~~

To see this, put $`q_\pm=q(1\pm1/(4\sqrt K))`$. Differentiating a Poisson mass with respect to $\ln q$ multiplies it by $k-K$. On the side $k\ge K$ the ratio of the mass at $`q_+`$ to that at $q$ is at least $`c\exp(c|k-K|/\sqrt K)`$ for an absolute $c>0$. Use $`q_-`$ on the other side. Indeed the log ratio at the real index $K$ is bounded below by an absolute constant by Taylor expansion, and the slope in $k$ is $`\ln(q_\pm/q)`$. Therefore $`|qh_I'|\ll\sqrt K(h_I(q_+)+h_I(q_-))`$, giving (5). Also $`|q J_I'(q)|\le\sqrt K`$ directly by Cauchy on the Poisson count, since $`J_I`$ itself averages an information between zero and one.

Bisect to depth $`\max(0,\lfloor\log_2(K/D^2)\rfloor)`$ starting from $I$. Every level is a length-weighted mean of subintervals whose lengths differ by at most one. At the bottom the expected counts are $O(D^2)$, so the direct derivative bound costs $O(D)$. At each higher level apply (5), which costs $O(d\ln(2d+2K))$ per level. The decomposition of $`J_I`$ is an exact identity at all rates for this fixed partition, so no derivative of a chosen depth is involved. We get

~~~math
             |q J_I'(q)|\ll d\ln(2d+2K)\ln(2+K/D^2).                 \tag{6}
~~~

For the second estimate in (4) it suffices to take $tD\le1/2$, since otherwise the right side is bounded below by a positive constant. At the central rate $q=M/n$, bisect the original interval only to depth $`\max(0,\lfloor\log_2(Mt^2)\rfloor)`$. If this depth is positive, the bottom counts are comparable to $t^{-2}$ at all rates between $(1-t)q$ and $(1+t)q$. At either endpoint the length-weighted mean of the bottom informations differs from the original one by $O(td\ln(2d+2/t))$, by summing the bounds for $`h_I`$ in a geometric series up the levels. At depth zero no such error occurs. Now integrate (6) on each bottom interval, where $K\ll t^{-2}$, over a log rate interval of length $O(t)$. This costs $`O(td(\ln(2d)+R_t)R_t)`$ as claimed.

## The derivative near the ordinary experiment

In the setting of (4) we have

~~~math
 \boxed{\displaystyle
   \mathcal D_t(M)\ll td R_t\big(\ln(2d)+R_t\big).}                   \tag{7}
~~~

First compare $`K_+`$ with a Poisson count of mean $(1+t)M$. Interpolate by the sum of a Poisson count of mean $(1+t-2v)M$ and twice an independent Poisson count of mean $vM$, from $v=0$ to $v=t$. The derivative of its law in $v$ is convolution by $`M(\delta_1-\delta_0)^{*2}`$, as seen from the probability generating function. The sum of absolute values of the first differences of a Poisson law of mean $a$ is at most $1/\sqrt a$ by the score formula. Split the first count into two independent halves of equal mean and apply one difference to each. The derivative therefore has sum of absolute values at most $2/(1+t-2v)\le4$. The comparison costs $O(t)$ for both bounded functions $j(k+i)$.

For $`J_1(M)=\mathbb E j(\mathop{\mathrm{Pois}}(M)+1)`$ and $`b_k=j(k)-j(k+1)\in[0,1]`$,

~~~math
 0\le -M J_1'(M)=\mathbb E[K b_K]\le -2M J'(M)+O(1).
~~~

Here $K$ is Poisson of mean $M$, and $`\mathbb E[K\,1_{\{K>2M\}}]\ll1`$ by the exponential moment bound, also for bounded $M$. Integrate between $(1-t)M$ and $(1+t)M$ in log scale. Thus, for any list,

~~~math
      \mathcal D_t(M)\le
       3\big(J((1-t)M)-J((1+t)M)\big)+O(t).                          \tag{8}
~~~

Applying (4) gives (7). There is a related bound directly on the derivative at zero,

~~~math
   \left|\partial_s L_s(M)\big|_{s=0}\right|
        \ll 1-M J'(M)
        \ll d\ln(2d+2M)\ln(2+M/D^2),                                \tag{9}
~~~

with only the second estimate using the power hypotheses. Indeed $`D_{C,E}=D_{E,C}`$ since either computes the mean difference between the sum of two separate entropy increments and the joint increment. By this symmetry, the parity comparison and the derivative identities used for (2), the absolute derivative is bounded by

~~~math
 M\big(D_{O,O}+2D_{O,O}^{+O}+D_{O,O}^{+2O}\big)
             =M\,\mathbb E[b_K+2b_{K+1}+b_{K+2}]
~~~

at zero, where $+2O$ adds two ordinary bits. For $M\ge1$, the last expectation multiplied by $M$ is
$`\mathbb E[(M+2K+K(K-1)/M)b_K]`$ by the Poisson mass ratios. On $K\le2M$ this costs at most $`9M\,\mathbb E b_K=-9M J'(M)`$, and the remaining tail costs $O(1)$ as before. For smaller $M$ use $`b_k\le1`$.

Consequently both $`L_s(M)`$ and the average gain $B(s,M)$ are within the error in (7) of $`L_0(M)`$ for all $`0<s\le t`$. If a sequence with $t\to0$ exhibits a drop by a fixed positive amount at any such $s$, then (1) and (8) force
$J((1-t)M)-J((1+t)M)\gg1$.
This conclusion about the two ordinary rates needs no degree assumption. In particular some intermediate $M'$ has $-M'J'(M')\gg1/t$. The [first drop under failure of uniform growth](the-first-drop-after-replacing-single-powers-by-signed-pairs.md#why-a-fixed-interval-would-suffice) would require this concentration at the ordinary half crossing. The degree in (4) and (7) still allows that behavior.
