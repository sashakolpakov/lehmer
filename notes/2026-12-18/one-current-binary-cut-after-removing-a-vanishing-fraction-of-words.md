# One current binary cut after removing a vanishing fraction of words

For a nonzero multiplier in the original prime cycle let $c(m)$ denote the probability of a match between two independent ordinary binary sums on the first $m$ powers. Write
~~~math
                 C(m)=\ln\frac{c(2m)}{c(m)^2}.
~~~
This is minus the log probability of agreement on both halves conditional on agreement of the totals. We show that at arbitrarily large dyadic $m$ **even the inequality $C(2m)\ge C(m)-o(m)$ fails** at eligible multipliers. But deleting at most $2^{1-\sqrt m}$ of the words by two explicit rankings gives an error $O(m^{3/4})$ in monotonicity. The errors are summable at the normalization needed for the growth problem. We can use the current cut for both selection and testing, dispensing with the maximum over earlier cuts in the [original carry criterion](one-ordinary-binary-carry-at-each-scale-of-the-original-prime-cycle.md).

## An ordinary binary counterexample

Take any power of two $d$, $m=4d$, and
~~~math
        \phi=(1+\sqrt5)/2,\qquad \alpha=\phi^{1/d},\qquad
        P(T)=T^{2d}-T^d-1 .
~~~
The first $d$ powers of $\alpha$ are independent over $\mathbb Q(\phi)$. Indeed $\phi$ is not a square in this real field since it has a negative real conjugate. At each subsequent step the positive square root just adjoined has its negative as another real conjugate, so the same argument applies. The tower has relative degree $d$ and $P$ is the minimal polynomial of $\alpha$.

At $\phi$ let $W_l$ count ordered pairs of length-$`l`$ words with equal sums. The recurrence is
~~~math
   W_0=1,\qquad W_1=2,\qquad W_2=4,\qquad
      W_l=2W_{l-1}+2W_{l-2}-2W_{l-3}\quad(l\ge3).
~~~
To prove this read the difference from high degree to low, sending state $s$ to $\phi s+\eta$ where $\eta=-1,0,1$ have multiplicities $1,2,1$. Every state on a return to zero has $|s|<1/(\phi-1)=\phi$, by summing the finite tail of possible corrections. Starting at zero this leaves only $0,\pm1,\pm(\phi-1)$. From $1$ one must go to $\phi-1$, and from there one can go to zero or back to one. The negative states give the reflected paths. First returns to zero thus have generating function $2z+2z^3/(1-2z^2)$. Summing concatenations gives the stated recurrence. In particular
~~~math
                     W_4=24,\qquad W_8=912,\qquad W_{16}=1310464 .
~~~
At $\alpha$ sorting the positions by residue modulo $d$ gives $d$ independent equality tests at $\phi$. The match probability at length $ld$ is $(W_l/4^l)^d$.

Take any sufficiently large prime $p$ admitting a reducing root $x$ of $P$, and set $n=\lceil\log_2p\rceil$. Such primes are unbounded by the [splitting construction](the-two-spectral-tails-at-a-minimum-of-binary-shift-volumes.md#obtaining-the-matrices-from-one-finite-cyclic-group). We can arrange $16d\le n$ and $n^{2d}\phi^n<p$ since $\phi<2$ and $d$ is fixed before choosing the prime. Every signed polynomial of length at most $n$ that is nonzero at $\alpha$ has absolute norm at most $n^{2d}\phi^n$ since $M(P)=\phi$. Therefore the entire binary partition transfers through the prime's bit length. Applying this also to $T^l-1$ for $1\le l<n$ gives $`\mathop{\mathrm{ord}}_p x\ge n`$. At these multipliers,
~~~math
  \boxed{\displaystyle
     C(m)-C(2m)
       =d\ln\frac{W_8^3}{W_{16}W_4^2}
       =d\ln\frac{20577}{20476}>0.}                                  \tag{1}
~~~
The drop is a fixed positive fraction of $-\ln c(m)=d\ln(4^4/24)$ as well. This example does not claim a drop of that size at minimizing multipliers.

## The two rankings

Now fix any odd prime $p$, put $n=\lceil\log_2p\rceil$ and use $x$ of order at least $n$. For each $2m\le n$ enumerate the $2^{2m}$ ordinary words. Let $A,B$ be their two length-$`m`$ sums, each starting at exponent zero, and $Z=A+x^m B$ the full sum. For each word record two integers,

* the number of words with the same $Z$,
* the number with the same pair $(A,B)$.

In each ranking discard the $2^{2m-\lceil\sqrt m\rceil}$ words with highest count, breaking ties arbitrarily, and use the remaining set $G$ after both deletions. For $m\le4$ use all words. Take two independent uniform words from $G$ and define
~~~math
 \begin{aligned}
   F(2m,x)&=-\ln\Pr_G(Z=Z'),
   \\ T(m,x)&=-\ln\Pr_G(A=A',B=B'\mid Z=Z').
 \end{aligned}
~~~
Both numbers are logs of rational comparisons. Each pair in the experiment consists of ordinary words with one bit per position. The word set retained at one width need not have any relation to the one retained at another.

Write $H(w,x)$ for the Shannon entropy in nats of the sum on an unrestricted length-$`w`$ word, and set
~~~math
       D(m,x)=2H(m,x)-H(2m,x).
~~~
Uniformly over $p,x,m$ and all ties, we have
~~~math
      |F(2m,x)-H(2m,x)|+|T(m,x)-D(m,x)|\ll m^{3/4}.                    \tag{2}
~~~
In particular whenever $m\le l$ and $2l\le n$,
~~~math
                     T(l,x)\ge T(m,x)-O(l^{3/4}).                    \tag{3}
~~~

### Proof

For either output $V=Z$ or $V=(A,B)$ write $\mu$ for its unrestricted law, $H$ for its entropy and $I=-\ln\mu(V)$. Each is an ordinary binary sum, the second in the product of two prime cycles. We use the [binary information tail bound](../2026-12-17/shannon-scale-exponential-tails-for-a-fair-binary-sum.md). For $0<s\le1/2$ and either sign it gives
~~~math
             \ln\mathbb E\exp(\pm s(I-H))\le 2Hs^2.
~~~
Here $H\le2m\ln2$. Taking $s=m^{-1/4}$ and $b=10m^{3/4}$ shows for all sufficiently large $m$ that each tail beyond $b$ has probability less than $2^{-\lceil\sqrt m\rceil}$. The low-information tail is entirely removed by its ranking. Thus the restricted law on $G$ has peak at most $e^{-H+b}/\Pr(G)$, bounding its collision probability from above. Conversely at least half the restricted mass lies on the values with $I\le H+b$, of which there are at most $e^{H+b}$. Cauchy–Schwarz bounds the restricted collision probability below by $e^{-H-b}/4$. Both bounds use $\Pr(G)\ge1-2^{1-\lceil\sqrt m\rceil}$ for large $m$.

These estimates give an error $O(m^{3/4})$ for each of the two log collision costs. The unrestricted entropies are $H(2m,x)$ and $2H(m,x)$ by independence. The difference of the restricted costs is exactly $T(m,x)$ since a pair match implies a total match. This proves (2), enlarging the constant for bounded $m$.

For a fixed multiplier the increments of $H(w,x)$ are decreasing. Each increment is the mutual information of the new independent bit with the enlarged sum. Removing the earliest bit can only increase it by data processing, and dilation by $x^{-1}$ restores the shorter word. Hence $D(m,x)$ increases with $m$ by comparing the next two increments at $2m$ with twice the next one at $m$. Now (2) gives (3).

## An exactly monotone list size from the unrestricted words

Given the total $Z$, allow at most $k$ guesses for the left sum $A$. At each total take the $k$ values with the largest pair counts in its fiber. Let $K(m,x)$ be the smallest $k$ that suffices to guess correctly on at least half **all** ordinary words. This is another integer calculation at just the current cut. We have
~~~math
     K(m,x)\le K(l,x)\quad(m\le l),\qquad
                   \ln K(m,x)=D(m,x)+O(1+\sqrt m).                    \tag{4}
~~~
For monotonicity align the two cuts, shifting the shorter word so that its last left and first right positions meet at the longer cut. Simulate the independent exterior bits, add their contribution to the given shorter total after scaling, and use the longer decoder. Subtract the known left exterior contribution from each guess and undo the scaling. The average success probability is the longer one, so a deterministic shorter decoder can do at least as well. This works for every allowed list length.

For the estimate take the conditional information $J=-\ln\Pr(A\mid Z)$ evaluated at the observed values. It is the information of $(A,B)$ minus that of $Z$, because $(A,Z)$ determines $(A,B)$. Thus its mean is $D(m,x)$. Its variance is $O(m)$ by the [variance bound](../2026-12-17/shannon-scale-exponential-tails-for-a-fair-binary-sum.md) for the same two outputs and the triangle inequality in the centered two-norm. With probability at least $3/4$ it is within $b=C\sqrt m$ of its mean. For the upper bound include every guess of conditional probability at least $e^{-D-b}$, with $D=D(m,x)$. For the lower bound, any list succeeds with probability at most $1/4+k e^{-D+b}$ by separating the event $J<D-b$. This proves (4).

Let $N(w,x)$ be the smallest number of values of the unrestricted length-$`w`$ sum covering at least half the words. The same argument with no side information gives
~~~math
            F_{\rm list}(w,x):=\ln(2N(w,x))=H(w,x)+O(1+\sqrt w).
~~~
The factor two keeps the denominator positive when one value already covers half the words.

## A single-cut growth test at the original prime

Let $\mathcal X$ be any nonempty set of multipliers of order at least $n$, fixed across widths. Put $J=\lfloor\log_2 n\rfloor$. For each $1\le i\le J$ choose any $x_i$ minimizing $F(2^i,x)$ over $\mathcal X$ and set
~~~math
           V_p=\sum_{i=1}^J
                      \frac{T(2^{i-1},x_i)}{F(2^i,x_i)} .
~~~
One may replace $T$ by $\ln K$. Independently, one may replace $F$ by $F_{\rm list}$ in both the selection and the denominator. Let $r_p$ denote the minimum log support per site at length $n$ over $\mathcal X$. Then
~~~math
           \boxed{\displaystyle
       1+V_p\asymp 1+\ln\frac{\ln2}{r_p}.}                              \tag{5}
~~~
In particular a uniform bound for either version over all primes with the full eligible set would give the desired uniform exponential growth. Neither the multiplier selection nor the summand requires any previous-width tests. With both list sizes the criterion uses only unrestricted words and their integer counts. It asks how many guesses suffice with and without the full endpoint as side information.

To prove this, let $A_i=\min_{x\in\mathcal X} H(2^i,x)$ and $a_i=2^{-i}A_i$. We have
~~~math
       A_i\gg 2^i/(1+i)^3,\qquad
       A_{i-1}\le A_i\le 2A_{i-1}.
~~~
For the first estimate apply the [all-order slope bound (4)](the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#an-ordinary-prime-field-estimate-with-no-totient-condition) at width $w=2^i\le n$ followed by the [degree lower bound](the-two-spectral-tails-at-a-minimum-of-binary-shift-volumes.md#comparing-consecutive-minima). The proof of that slope bound works unchanged with $p>2^{w-1}$ and order at least $w$. The saturation step needs $e^{(2w-2)(\ln2)/3}<p$, and the cycle argument uses distinct powers. Shannon entropy dominates the negative log peak. The second estimate follows from independent addition and subadditivity.

By (2) or the list estimate, the selected $H(2^i,x_i)$ is at most $A_i+O(2^{3i/4})$. Thus $F(2^i,x_i)\asymp A_i$ at all sufficiently large indices uniformly. For bounded indices the denominator stays positive as well. Indeed for $m\ge5$ the two deletions retain at least three quarters of the words, while any single total has unrestricted mass at most $1/2$ by conditioning on the first bit. At $m\le4$ all words are retained. The list denominator is always at least $\ln2$.

Set $L_i=2A_i-A_{i+1}$. For $1\le i\le J$,
~~~math
 \begin{aligned}
       L_{i-1}&\le D(2^{i-1},x_i)+O(2^{3i/4}),
       \\ D(2^{i-1},x_i)&\le L_i+O(2^{3i/4})\quad (i\lt J).
 \end{aligned}
~~~
For the first inequality test the selected multiplier at the preceding width. For the second use monotonicity of $D$ and test it at the next width. By (2) or (4) we can replace the middle quantities by either numerator. The normalized errors sum to $O(1)$ since $\sum_i(1+i)^3 2^{-i/4}<\infty$. The final term is bounded by an absolute constant using (2) or (4) and $D(m,x)\le H(2m,x)$. Finally $L_{i-1}/A_i$ and $L_{i-1}/A_{i-1}$ are both comparable to $\ln(a_{i-1}/a_i)$ since $1\le a_{i-1}/a_i\le2$. Summing gives $1+V_p\asymp 1+\ln(a_0/a_J)$. The [binary support comparison](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) and $2^J\le n<2^{J+1}$ give $a_J\asymp r_p$ as in the original criterion, proving (5).

The deletion is small in the uniform distribution of words. Its probability conditional on a collision can be much larger. In fact let $E$ be the event that both words are retained, and let $U$ and $V$ be the original total and pair match events, respectively. Exactly
~~~math
                    C(m)-T(m,x)=
                    \ln\frac{\Pr(E\mid V)}{\Pr(E\mid U)} .
~~~
Thus any decrease in the untrimmed costs beyond the error in (3) can be traced to the relative change of these two survival probabilities. Formula (1) shows why their logs cannot be treated as uniformly negligible. The uniform bound in (5) remains open.
