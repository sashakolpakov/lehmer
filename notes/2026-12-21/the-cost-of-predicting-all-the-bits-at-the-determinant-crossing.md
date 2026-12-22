# The cost of predicting all the bits at the determinant crossing

Let $\alpha$ be a nontorsion algebraic unit, $P$ its minimal polynomial, $d$ its degree and $H=\ln M(P)$. Take independent fair bits $`B_i`$ and put

~~~math
 X_i=2B_i-1,\qquad Y_n=\sum_{i=0}^{n-1} B_i\alpha^i,\qquad
 a_{i,n}=\mathbb E\big[\mathbb E(X_i\mid Y_n)^2\big],\qquad
 A_n=\sum_{i=0}^{n-1}a_{i,n}.
~~~

A fiber is the set of bit strings giving one value of $`Y_n`$. Thus $`A_n`$ bounds the expected number of bits constant on the fiber of a random string. The distribution gives each fiber weight proportional to its size.

## Estimates at a degree record

In the power basis of $\mathbb Z[\alpha]$ let $`V_n`$ have columns $\alpha^i$, $0\le i\lt n$. Put

~~~math
 F_n=\tfrac12\ln\det(V_nV_n^\top)\quad(n\ge d),\qquad
 \lambda_n=1-\exp(-2(F_n-F_{n-1}))\quad(n>d).
~~~

These are the log covolume of the lattice of fitting multiples of $P$ and the squared length of the projection of either endpoint coordinate vector onto the row space, respectively. The first identity follows by complementary minors since the first $d$ columns form the identity. The second follows by deleting an endpoint in the Gram determinant. At the left endpoint this uses unimodularity of multiplication by $\alpha$.

Write $`h_b`$ for the least positive log measure of a unit of degree at most $b$. Suppose $H$ is sufficiently small, $`H\lt h_{d-1}`$, and

~~~math
 J=\ln(1/H),\qquad L=\ln d,\qquad
 D_0=\max\{d,\lceil C_1dLH^{1/3}/J\rceil\},\qquad H\le 2h_{D_0}
~~~

for a sufficiently large absolute $`C_1`$. If the measure gap fails, there are infinitely many such records by the [record argument after (2)](the-binary-support-at-the-width-of-the-determinant-excess.md#consequences-for-small-measures). Define the crossing and its error by

~~~math
 E_P(w)=F_{w+d}-wH,\qquad
 M=\min\{w\ge 1:E_P(w)\le \theta wH\},\qquad
 R=d+MH^2+H\sqrt{dMJ}
~~~

with $\theta>0$ fixed sufficiently small. For $N\ge M$ put $U=1+\ln(N/M)/J$. We prove

~~~math
 \boxed{\begin{aligned}
 d\le A_N&\ll d+MH^2U+H\sqrt{dMJU}+N e^{-c/H},
 \\ 0\le\sum_{n=\lceil M/2\rceil}^{N}
    (a_{0,n}+a_{n-1,n}-2\lambda_n)&\ll R+NH^3 .
 \end{aligned}}                                                      \tag{1}
~~~

The second line also bounds the sum over any subset of those lengths. Its summands measure squared prediction errors above the best linear predictions at the two ends. At $N=M$ the first line gives $`A_M\ll R\ll M H^{4/3}/J`$. When $HLJ\le1$ this is $`A_M\asymp d`$, matching the $d$ linear directions read exactly. Compare the [earlier finite length correction](what-repeated-noisy-observations-can-recover-from-a-slow-word.md#an-exponential-estimate-with-the-finite-length-error).

In fact the first upper bound holds for the mutual information between the sum and a noisy reading of the **entire input** in which each sign is independently flipped with probability $99/200$. At $N=M$ each bit in the middle half has $`a_{i,M}\ll R/M`$. The endpoints satisfy $`a_{0,M},a_{M-1,M}\ge 1-e^{-2H}`$ by the endpoint projection and Jensen's bound $`F_n-F_{n-1}\ge H`$.

## Two copies and the two endpoint errors

Write $\mathsf H$ for discrete entropy in nats and put

~~~math
 G_n=F_n+\tfrac d2\ln(\pi e/2)-\mathsf H(Y_n).
~~~

For every $n\ge d$ we have $`G_n\ge0`$. Indeed take independent $A,B$ each distributed as the sum $`Y_n^{[t]}`$ of $t$ independent copies of $`Y_n`$. The pair $A+B,A-B$ determines $A,B$. Each output has entropy $`\mathsf H(Y_n^{[2t]})`$ by symmetry up to translation. Both have the same residue modulo $2\mathbb Z[\alpha]$, uniform because of the first $d$ bits. Their mutual information is at least $d\ln 2$. Consequently

~~~math
 \mathsf H(Y_n^{[2t]})\ge\mathsf H(Y_n^{[t]})+\tfrac d2\ln 2.
~~~

Iterate along powers of two. Adding independent uniform noise on the unit power-basis cube gives differential entropy $`\mathsf H(Y_n^{[t]})`$ and covariance $`tV_nV_n^\top/4+I/12`$. The Gaussian upper bound as $t\to\infty$ at fixed $n$ proves the claim.

Suppose $m\ge 4d$ and $`F_m\le C m H`$ with $C$ fixed. For $n>m$ write $\Pi$ for the projection onto the rows of $`V_n`$. Then every diagonal entry of $\Pi$ is $`O_C(H)`$. Indeed each site is an endpoint of a subinterval of length $\lfloor m/2\rfloor$, and projection off the kernel just on that interval gives an upper bound. Use the endpoint formula there and the decreasing increments of $`F_j`$ from orthogonalizing successive shifts of $P$.

At either endpoint $i$ put $`Z=\mathbb E(X_i\mid Y_n)`$ and $`W=(\Pi X)_i`$. Since $W$ is determined by $`Y_n`$,

~~~math
 \delta=\mathbb E(Z-W)^2=a_{i,n}-\lambda_n\ge0 .
~~~

The entropy increment $`\mathsf H(Y_n)-\mathsf H(Y_{n-1})`$ equals the information on this endpoint, since fixing it leaves a translated or scaled shorter sum. The binary divergence series bounds the increment below by $\mathbb E(Z^2/2+Z^4/12)$. With $`c_j=\Pi_{ij}`$ we have

~~~math
 \mathbb E W^4=3\lambda_n^2-2\sum_j c_j^4
             \ge 3\lambda_n^2-O_C(H^3),\qquad
 \mathbb E W^6\le15\lambda_n^3.
~~~

Here $`\sum c_j^2=\lambda_n`$, $`|c_j|\ll_C H`$ by Cauchy–Schwarz on the projected coordinates, and the sixth moment follows by pairing equal indices. Convexity gives $`\mathbb E Z^4\ge\mathbb E W^4-4\sqrt{15\lambda_n^3\delta}`$. Absorbing the square root yields

~~~math
 \mathsf H(Y_n)-\mathsf H(Y_{n-1})
 \ge -\tfrac12\ln(1-\lambda_n)+\tfrac14\delta-O_C(H^3).
~~~

Since the logarithmic term is $`F_n-F_{n-1}`$, summing for both ends and using $`G_N\ge0`$ gives

~~~math
 \sum_{n=m+1}^N(a_{0,n}+a_{n-1,n}-2\lambda_n)
 \le 8G_m+O_C((N-m)H^3).                                            \tag{2}
~~~

## A noisy reading at one length

Let $`O_n`$ be the noisy sign vector with independent flips as above, so $`\mathbb E(O_{n,i}\mid X_i)=X_i/100`$. Its coordinates are independent without conditioning. Thus

~~~math
 \frac{A_n}{20000}\le\sum_{i\lt n}\mathsf I(Y_n;O_{n,i})
     \le\mathsf I(Y_n;O_n).                                          \tag{3}
~~~

The first inequality uses binary divergence. Also $`A_n\ge d`$ for $n\ge d$ since $\Pi X$ is read exactly and has mean squared norm $d$.

For $N\ge n$ the information in (3) at $N$ is at most $\lceil N/n\rceil$ times the one at $n$. Partition into full blocks of length $n$ with a possible shorter initial remainder. Reveal the noisy remainder first. Its information about $`Y_N`$ is bounded by its information about the sum on the first $n$ positions since the remaining summands are independent. This is bounded by the full information at length $n$. At each subsequent block, additionally revealing the true signs outside the block can only increase the information of its noisy signs about the output given earlier observations. Indeed those signs are independent of the outside data. The resulting bound is again the information at length $n$.

We use [conditions (3) of the determinant estimate](the-binary-support-at-the-width-of-the-determinant-excess.md#an-estimate-using-the-actual-determinant). For clarity these require

~~~math
 \begin{gathered}
 0\lt u\le H,\quad K=\ln(1/u)\le\kappa/H,\quad B\ge K\ln K,\quad X=dB,\quad
 E_P(\lfloor X/u\rfloor)\le 2X,
 \\ D=\max\{d,\lceil C_2Xu^{1/3}/K\rceil\},\qquad h_D\ge u/2,\qquad
 \sigma=1+HB+\sqrt{HBJ}.
 \end{gathered}                                                       \tag{4}
~~~

A strict degree record excludes a pure substitution $`P(T)=P_0(T^s)`$ with $s>1$, since the smaller polynomial would have the same measure. The [two minimizations](the-binary-support-at-the-width-of-the-determinant-excess.md#two-minimizations-with-different-thresholds) give a width $m$ in $`[n_0,2n_0]`$ with $`n_0=\lceil A_0 X/u\rceil`$ for a fixed absolute $`A_0`$, and a polynomial $P A$ with $A$ a product of cyclotomic factors, allowing $A=1$. At this width the [terminal collision estimate (12) together with (10)](the-binary-support-at-the-width-of-the-determinant-excess.md#recovering-the-binary-count-at-the-terminal-width) gives

~~~math
             G_m+\mathsf I(Y_m;O_m)\ll d\sigma .                     \tag{5}
~~~

Indeed, given any $`O_m`$, the bits remain independent with sign means of magnitude $1/100$. By (12) there the entropy of the reading modulo $PA$ is at least its negative log collision probability, at least $`F_{PA}(m)-O(d\sigma)`$ in the notation of that proof. By (10) there this determinant logarithm is at least $`F_m-O(d\sigma)`$ and the log support modulo $A$ is $O(d\sigma)$. Readings modulo $P,A$ jointly determine the reading modulo $PA$ by coprimality over the rationals. Thus $`\mathsf H(Y_m\mid O_m)\ge F_m-O(d\sigma)`$, proving (5).

## From the crossing to every later length

First take $u=H$ and $`B=B_0=\theta MH/d`$ in (4). The [first crossing estimate (14)](the-binary-support-at-the-width-of-the-determinant-excess.md#the-first-width-defined-by-the-determinant) verifies these conditions and gives $`H^{-1/3}J\ll B_0\le3L`$, which also implies $R/M\ll H^{4/3}/J$. Fix $\theta$ small enough that $`2\lceil A_0\theta M\rceil\le M/16`$ for all large $M$. We have $m\asymp M$, $m\ge4d$ and $`F_m\le mH+E_P(M)\ll mH`$. Now (5) gives $`G_m+\mathsf I(Y_m;O_m)\ll R`$. Equation (2) proves the endpoint assertion of (1), and the block argument proves the information bound for $`M\le N\le e^{h_0}M`$ for every fixed $`h_0`$.

For the middle-half assertion, every position of a length-$`m`$ interval can be placed at a specified middle site of the length-$`M`$ word. Adding the outside bits independently reduces squared prediction by conditional Jensen. Hence the site's squared prediction is at most $`A_m/m\ll R/M`$.

For $h=\ln(N/M)$ with $`h_0\le h\le\kappa/(2H)`$, take

~~~math
 B=C_3 B_0 U,\qquad u=C_3 H U e^{-h},\qquad X/u=\theta N .
~~~

Choose $`C_3`$ sufficiently large. Indeed the [angular width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives

~~~math
 E_P(\lfloor\theta N\rfloor)
 \ll (E_P(M)+d)\left(1+\frac{h}{\ln(M/d)}\right)
 \ll d B_0 U
~~~

by monotonicity if $\theta N\le M$, and otherwise by the comparison with the variational energy at $M$. Here $\ln(M/d)\ge J$. Choose $`h_0`$ sufficiently large after $`C_3`$, so $u\le H$ and $(J+h)/2\le K\le J+h\le\kappa/H$. Since $\ln K=O(J)$ and $`B_0/J\gg H^{-1/3}`$, we have $B\ge K\ln K$. Finally

~~~math
 Xu^{1/3}/K\ll d B_0 H^{1/3} U^{1/3}e^{-h/3}/J
             \ll d L H^{1/3}/J .
~~~

Increasing $`C_1`$ ensures $`D\le D_0`$, which verifies (4). The new width $m\asymp N$ satisfies $m\le N$ and (5) gives the first three terms in the claimed information bound by the block argument.

For larger $N$ use that argument with block length $\lfloor M\exp(\kappa/(2H))\rfloor$. The bound just obtained there is $O(M)$ since $U\ll1/(HJ)$ and $d\ll M$. This gives the last term of (1), finishing the proof.

## Prescribing several bits in one fiber

Write $`T_N=d+MH^2U+H\sqrt{dMJU}+N e^{-c/H}`$. For any fixed set $S$ of $k\ge1$ sites in the middle half of the word, with arbitrary spacings,

~~~math
 \boxed{\displaystyle
 \mathbb E\max_{\epsilon\in\{-1,1\}^S}
 \left|2^k\Pr(X_S=\epsilon\mid Y_N)-1\right|^2
 \ll k\,(101^k-1)^2 T_N/N .}                                              \tag{6}
~~~

In particular at $N=M$ and $k\le J/100$ this is $O(H^{6/5})$. Every sign pattern on those sites occurs in the fiber with probability $1-O(H^{6/5})$ over the initial random word, simultaneously for all patterns on the chosen sites. When $N\ge M\exp(\kappa/(2H))$, the same conclusion holds with exponentially small failure probability $O(e^{-c'/H})$ even for $k\le c'/H$ for a sufficiently small absolute $c'>0$.

To prove (6), put $l=\lfloor 7N/8\rfloor$. The preceding block bounds give $`\mathsf I(Y_l;O_l)\ll T_N`$, including when $l\lt M$ by using (5) with $`B=B_0`$. Each interval of length $l$ contains $S$. Thus for every $0\le r\le N-l$,

~~~math
 \mathsf I(Y_N;O_{N,S})
 \le \mathsf I(Y_l;O_{l,S-r})
 \le\sum_{i\in S-r}\mathsf I(Y_l;O_{l,i}\mid O_{l,[0,i)}).
~~~

Here subscripts after a comma restrict the noisy signs. The first inequality drops independent outside summands. The second uses the chain rule and independence of the noisy coordinates, so conditioning on more earlier coordinates can only increase the terms. Each position is counted at most $k$ times over $r$. This proves $`\mathsf I(Y_N;O_{N,S})\ll kT_N/N`$.

Given the sum, write $p$ and $q$ for the conditional laws of the true and noisy signs on $S$ and $`u_0`$ for uniform probability there. Independent flips multiply every Walsh coefficient of degree $j$ by $100^{-j}$. Each nonconstant Walsh character has expectation zero under $`u_0`$ and magnitude one. By Pinsker's inequality its expectation under $q$ has magnitude at most $`\sqrt{2D(q\|u_0)}`$, where $D$ denotes relative entropy. Walsh inversion gives

~~~math
 \max_\epsilon |2^k p(\epsilon)-1|
 \le\sum_{j=1}^k\binom{k}{j}100^j\sqrt{2D(q\|u_0)}
 =(101^k-1)\sqrt{2D(q\|u_0)} .
~~~

Squaring and averaging proves (6). A missing pattern has squared discrepancy one or more. In the long range the block estimate gives $`T_N/N\ll e^{-c''/H}`$ after decreasing the constant in the exponent, proving the claim for $k\le c'/H$.

If $P(x)=0$ modulo a prime, the ordinary binary sum with multiplier $x$ is a function of $`Y_N`$. The upper bounds on $`A_N`$, the noisy information, the middle-bit predictions and (6) therefore hold in the prime cycle too. Equality of labeled partitions transfers all the predictions exactly.

## Revealing the prescribed signs in order

There is a direct estimate at **any nonzero** multiplier in a prime field, and at any nonzero algebraic multiplier. Write $`Y_N`$ for the binary sum and $`g_N=N^{-1}\ln|\mathop{\mathrm{supp}}Y_N|`$. For any $k$ prescribed sites $S$ in the first three quarters $[0,3N/4)$ of the word, put

~~~math
 D_S=\max_{\epsilon\in\{-1,1\}^S}
         \left|\sqrt{2^k\Pr(X_S=\epsilon\mid Y_N)}-1\right|.
~~~

Then

~~~math
              \boxed{\mathbb E D_S^2\ll 2^k g_N .}                    \tag{7}
~~~

In particular the probability of even one missing pattern is $`O(2^k g_N)`$. This removes the factor $k$ in the estimate from applying the chain rule on translates directly to the true signs.

Order $S$ as $`i_1<\cdots<i_k`$. Given $`Y_N`$ let $`p_j`$ be the conditional probabilities of the first $j$ prescribed signs and let $`b_j(a)`$ be the predicted mean of $`X_{i_j}`$ at prescribed prefix $a$ of length $j-1$. Set it equal to zero on zero-mass prefixes. The corresponding random variable is $`B'_j=b_j(X_{i_1},\ldots,X_{i_{j-1}})`$. For $`l=N-i_j`$,

~~~math
 \tfrac12\mathbb E(B'_j)^2
 \le\mathsf I(Y_N;X_{i_j}\mid X_{i_1},\ldots,X_{i_{j-1}})
 \le\mathsf H(Y_l)-\mathsf H(Y_{l-1})
 \le \mathsf H(Y_N)/l\ll g_N .
~~~

Indeed the first step is binary divergence. Revealing all preceding bits increases the information by independence. This gives the first-bit information of the remaining word since multiplication by the multiplier is invertible. Such increments decrease with length by adding independent noise. Finally $l\ge N/4$.

Let $`f_j=\sqrt{2^j p_j}`$ and $`f_0=1`$. For a sign $e$ we have

~~~math
 |f_j(a,e)-f_{j-1}(a)|\le f_{j-1}(a)|b_j(a)|,
 \qquad
 \mathbb E\sum_a f_{j-1}(a)^2 b_j(a)^2=2^{j-1}\mathbb E(B'_j)^2 .
~~~

The first inequality uses $`|\sqrt{1+x}-1|\le|x|`$ for $x\ge-1$. Thus the $L^2$ norm of the maximum increment over all prefixes and next signs is $`O(2^{j/2}\sqrt{g_N})`$. Sum these norms geometrically to obtain (7).

## Beyond the logarithm of the reciprocal rate at the crossing

Return to the records of (1). Write $`\mathcal M_S`$ for the event that some sign pattern on $S$ is absent from the fiber. For $N\ge M$ and $S$ as in (7),

~~~math
 \boxed{\Pr(\mathcal M_S)\ll
       2^k\left(R/N+H^3+H\exp(-c/(k^2H))\right).}                    \tag{8}
~~~

For example, at $N=M$ this tends to zero for

~~~math
 k\le\tfrac43\log_2(1/H)+\tfrac12\log_2 J .
~~~

At $`N\ge\max\{M,R/H^3\}`$ one can take $`k\le (3-\epsilon)\log_2(1/H)`$ for any fixed $`0<\epsilon<3`$. The bound holds for every reduction modulo a prime, since every native fiber is contained in its reduced fiber.

Indeed (2) with $m\le M/16$ and $`G_m\ll R`$ supplies a single length $l$ between $N/8$ and $N/4$ with

~~~math
 \mathbb E(Z-W)^2\ll R/N+H^3,\qquad
 Z=\mathbb E(X_0\mid Y_l),\qquad W=(\Pi X)_0 ,
~~~

where $\Pi$ is the length-$`l`$ row projection. The linear prediction $W$ is a sum of independent signs with squared coefficients summing to $`\lambda_l\ll H`$. Its moment generating function is at most $\exp(C H t^2)$ at argument $t$, by $\cosh u\le e^{u^2/2}$. Hence for $\tau>0$, integrating the Gaussian tail gives

~~~math
 \mathbb E (|Z|-\tau)_+^2
 \le 2\mathbb E(Z-W)^2+2\mathbb E(|W|-\tau)_+^2
 \ll R/N+H^3+H\exp(-c\tau^2/H).
~~~

At site $`i_j`$, additionally reveal every sign outside the length-$`l`$ interval starting at that site. This includes all earlier prescribed sites. The new posterior mean has the law of $Z$ by independence. Thus $`B'_j`$ satisfies the same bound by conditional Jensen.

Put $`D^{(j)}=\max_a|f_j(a)-1|`$ at level $j$ and

~~~math
 U_j=\max_a f_{j-1}(a)(|b_j(a)|-\tau)_+ .
~~~

The preceding increment inequality gives

~~~math
 D^{(j)}\le(1+\tau)D^{(j-1)}+\tau+U_j,\qquad
 \|U_j\|_{L^2}^2\le 2^{j-1}\mathbb E(|B'_j|-\tau)_+^2.
~~~

Take $\tau=1/(4k)$. Iteration from $D^{(0)}=0$ gives $`D^{(k)}\le e^{1/4}-1+e^{1/4}\sum_j U_j`$. A missing pattern implies $D^{(k)}\ge1$. Sum the $L^2$ norms of $`U_j`$ geometrically and apply Markov's inequality to the square of the sum. This proves (8).

The same recurrence with $\tau=\sqrt{C HJ}$ for sufficiently large absolute $C$ gives, for $k\sqrt{HJ}\le1$,

~~~math
                 \mathbb E D_S^2\ll k^2HJ+2^k(R/N+H^3).
~~~

Indeed $(1+\tau)^k$ stays bounded, $(1+\tau)^k-1\ll k\tau$, and $H\exp(-c\tau^2/H)\le H^3$. Thus at either cutoff the conditional probabilities are uniformly $(1+o(1))2^{-k}$ in probability. The statements cover all patterns on one prescribed set of sites in the stated range.

## Translating the sums on arbitrary deleted positions

Here the multiplier $x$ can again be any nonzero residue modulo a prime. For any set of sites $I\subseteq[0,N)$ let $A(I)$ be the sums of subsets of the powers on $I$, counted without multiplicity. Put $A=A([0,N))$ and $`g_N=(\ln|A|)/N`$. Given $S$ of size $k\ge1$ anywhere in the word, define

~~~math
          C_S=\{y:y-A(S)\subseteq A([0,N)\setminus S)\}.
~~~

Then, with $`Y_N`$ the original sum of fair bits,

~~~math
 \boxed{\displaystyle
     \Pr(Y_N\notin C_S)\le 12(k+1)2^k g_N .}                         \tag{9}
~~~

In particular, **if deleting $S$ leaves no translate of $A(S)$ in the remaining sums**, then

~~~math
                |A|\ge\exp\left(\frac{N}{12(k+1)2^k}\right).
~~~

Indeed $-A(S)$ is a translate of $A(S)$ by complementation. The same lower bound multiplied in the exponent by $\eta$ holds if the probability outside $`C_S`$ is at least $\eta$. This gives a sufficient obstruction entirely within one prime cycle. It remains open whether such an obstruction with bounded $k$ and fixed $\eta>0$ must occur at every eligible input.

For the proof take a longest run of unselected sites, of length at least $(N-k)/(k+1)$, allowing either end run. Order the selected sites on the left increasingly, followed by those on the right decreasingly. If every site is selected use an empty run at the right end. Each time a site is tested, the interval from that site through the far end of the run contains no previously tested site and has length $l\ge(N+1)/(k+1)$.

Reveal all signs outside that interval to upper bound the information in the next bit as in (7). For either endpoint the information is $`\mathsf H(Y_l)-\mathsf H(Y_{l-1})`$, since fixing the endpoint leaves a consecutive block. Thus $`\mathbb E(B'_j)^2\le2(k+1)g_N`$ for this ordering. The same geometric summation gives

~~~math
       \mathbb E D_S^2
       \le 2(k+1)g_N\left(\sum_{j=1}^k2^{(j-1)/2}\right)^2
       \le 12(k+1)2^k g_N .
~~~

A value $y$ is in $`C_S`$ exactly when every prescribed pattern occurs on its fiber. This proves (9).

For a family $\mathcal S$ of sets, if $`12g_N\sum_{S\in\mathcal S}(|S|+1)2^{|S|}\le1/2`$, the intersection of all the $`C_S`$ has probability at least $1/2$. It contains at least $`|A|^{1/96}/2`$ distinct outputs by the [largest atom estimate (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). Each such output supplies a common value $y$ in the translated inclusions, with different completions allowed for each mask and pattern.
