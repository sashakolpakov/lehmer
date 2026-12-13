# Visits to minimum-boundary sets in the binary affine graph

Let $p$ tend to infinity through primes, put $n=\lfloor\log_2p\rfloor$, and fix $0<\theta<1$. Let $x\in\mathbb F_p^\times$ be the reduction of an algebraic unit $\alpha$ of degree $d\le\log n$ at a degree-one place. Write $H=\log M(\alpha)>0$. The following assertions hold along any sequence with $H\to0$. They hold unconditionally at $x=2$ with $H=\log2$ for the fair walk, including the conclusions on residence times and Poisson entrances.

Put $k=\lfloor p^\theta\rfloor$, $L=(\log k)/H$, $g_i(z)=xz+i$ and $b_i(A)=|g_i(A)\setminus A|/|A|$. The escape probability of a uniform starting vertex in $A$ with digit bias $q$ is $b_q=(1-q)b_0(A)+qb_1(A)$, where subscripts on $b_i(A)$ indicate the individual maps. Then
```math
 \min_{0<|A|\le k} L b_{1/2}=1+o(1).
```
For every sequence of cuts attaining $Lb_{1/2}\to1$, their size is $k^{1-o(1)}$. In the small-$`H`$ regime each individual escape probability satisfies $L b_i(A)\to1$. Write $`q_*=(1-1/\sqrt3)/2`$. For the stationary walk with any digit bias in $`[q_*,1-q_*]`$, the following describe each such cut. At $x=2$ use fair digits.

* Sample a visit at its entrance edge. Its consecutive length divided by $L$ tends to one in mean absolute deviation.
* There is a function $h:A\to[0,1]$ such that its distribution under the uniform law of $A$ tends to uniform on $[0,1]$. At a stationary time in $A$, the elapsed time since entry divided by $L$ differs from $h(X_0)$ by a quantity tending to zero in probability. The same function works for all biases in the indicated interval. The time until exit divided by $L$ approaches $1-h(X_0)$ in the same sense.
* The entrance times multiplied by $\rho=(|A|/p)b_q$ converge under the stationary law to a Poisson point process of rate one. In particular the limiting rate of *visits* is smaller than the density of $A$ by a factor asymptotic to $L$.

The scale $L$ still depends on the unknown $H$. The fixed-base example shows that these visit laws alone impose no new lower bound on $H$.

## An upper bound by dilation averaging

Take $t=\lfloor(\log k-C(d+1)\log(2+\log p))/H\rfloor=(1-o(1))L$, and $B=\lceil t^2\rceil$. Here and below all displayed lengths are eventually positive. The bound $1/H\ll d$ follows for algebraic units from the house bound and suffices to make all lengths polylogarithmic in $p$. [Dimitrov's house theorem](https://arxiv.org/abs/1912.12545)

Write $D(z)=xz$, $T(z)=z+1$. Let $\nu$ be the law of the sum of $t$ powers of $x$ with independent uniform digits in $`\{0,\ldots,B-1\}`$. Define the probability measure $`\mu=t^{-1}\sum_{j=0}^{t-1}(D^{-j})_*\nu`$. Telescoping gives $`\|D_*\mu-\mu\|_{\rm TV}\le 1/t`$. For each $j$, the $`j`$th input digit contributes with coefficient one after $D^{-j}$, so $`\|T_*\mu-\mu\|_{\rm TV}\le1/B`$. The number of vertices in its support is at most $t(C_0 tB)^d\exp((t-1)H)$. Indeed the conjugate coordinate radii for the native word are at most $tB\max(1,|\sigma\alpha|)^{t-1}$. Two distinct integral endpoints cannot share a coordinate cell of side $1/2$, since their difference would have nonzero integral norm of absolute value less than one. Each dilation preserves cardinality. At $x=2$ use the ordinary interval of width $B2^t$ instead. Taking $C$ sufficiently large ensures this support fits in $k$. Integrating the outgoing cut sizes of the superlevel sets of $\mu$ gives exactly the total variation defects of the respective permutations. The integrated level-set sizes sum to one. Some nonempty level set has $b_{1/2}\le1/t+1/B$.

## A common additive interior for all original directions

Along the small-$`H`$ sequence one near-minimizing cut can be chosen with nearly all of its vertices admitting the entire coefficient box on the original $n$ sites. Put $B=\lceil\exp(\sqrt{\log p})\rceil$, $Z=\lfloor B^{1/2}\rfloor$ and
```math
 Q_Z=\left\{\sum_{i=0}^{n-1} c_i x^i:\ c_i\in\mathbb Z,\ |c_i|\le Z\right\}.
```
There exists $A$ of size at most $k$ with $Lb_{1/2}\to1$ and
```math
 \frac{|\{v\in A:v+Q_Z\not\subset A\}|}{|A|}
                   \le (1+o(1))B^{-1/4}.
```
The probability here is for a uniformly sampled vertex, and all coefficient assignments fit at each successful vertex.

In the averaging construction use $t$ dilations but take $t+n$ input digits with range $[0,B-1]$. One can choose $t=(1-o(1))L$ so that $t(C_0(t+n)B)^d e^{(t+n)H}\le k$. Indeed $nH=o(\log p)$, $d\log B=o(\log p)$ and $L$ is polylogarithmic. In the $`j`$th dilated word each direction $x^i$ for $0\le i<n$ is at digit $i+j$. Restrict those $n$ digits to $[Z,B-1-Z]$, retaining the original weights as a subprobability. From each such word every prescribed $w\in Q_Z$ can be added by moving these digits, injectively for a fixed choice of coefficients of $w$. Thus its restricted measure at $v$ is at most the original dilated measure at $v+w$ simultaneously for all $w$. Averaging the dilations gives
```math
 1-\sum_v\min_{w\in Q_Z}\mu(v+w)
     \le 1-(1-2Z/B)^n\le 2nZ/B.
```
The left side is the integrated exceptional size of the superlevel cuts in the assertion. Their integrated directed fair boundary is at most $1/t+1/B$ as before, and their integrated size is one. Weight the exceptional-size integral by $B^{1/4}/L$ and add the boundary integral. The total is $(1+o(1))/L$ since $nZ/B^{3/4}=o(1)$. Hence some nonempty level set has the stated exceptional fraction and achieves the sharp boundary bound.

## The time a path can remain in a small set

For a fixed sufficiently small $\epsilon>0$, take $m=\lceil(1+\epsilon)L\rceil$ with $(1+\epsilon)\theta<1$. Every length-$`m`$ binary equality at the prime lifts to the native unit. Otherwise the nonzero integral norm of the difference is divisible by $p$ and bounded above by $m^d e^{(m-1)H}<p$. For independent biases $`q_j\in[q_*,1-q_*]`$, the native collision probability is at most $\exp[-m(H-O(H^3))]$. The established constant-bias bound at $`q_*`$ proves this for all such schedules: on the dual torus each squared characteristic factor is $1-4q_j(1-q_j)\sin^2(\pi u)$, which lies between zero and the factor at $`q_*`$. Cauchy–Schwarz therefore gives, for some $c_\epsilon>0$ and every $|A|\le k$,
```math
 \sup_z \Pr_z(X_m\in A)\le\sqrt{k\exp[-m(H-O(H^3))]}\le p^{-c_\epsilon}.
 \tag{1}
```
For any greater time apply this to its last $m$ transitions. At $x=2$ the fair word is uniform on $2^m$ consecutive integers, distinct modulo $p$ at this width. The bound there is $k/2^m$. [Biased native collision estimate, equation (1)](../../solved-conjectures/research/lehmer-mahler-measure/biased-binary-differences-and-the-largest-polynomial-residue-class.md)

For a homogeneous bias, start the walk uniformly on the field. Its law is stationary. Conditional on $X_0\in A$, the probability of any exit by time $m$ is at most $mb_q$, by bounding every exit-edge probability before conditioning by $(|A|/p)b_q$. Equation (1) makes that probability at least $1-p^{-c_\epsilon}$. Sending $\epsilon$ to zero gives $\liminf Lb_q\ge1$. If $|A|\le k^{1-2\epsilon}$ on a subsequence, one uses $m=\lceil(1-\epsilon)L\rceil$ in the same argument, with $|A|$ in place of $k$ in (1). This precludes $Lb_{1/2}\to1$. Finally $`b_{q_*}`$ and $`b_{1-q_*}`$ average to $b_{1/2}$. Both achieve the lower bound on a fair near-minimizer, so solving the two linear equations yields $L b_i(A)\to1$ for $i=0,1$.

## A deterministic age at a random vertex

Use a two-sided stationary walk. It is irreducible since the two permutations generate the translation, and aperiodic since zero has a self-loop. An entrance is a time with $X_{-1}\notin A$, $X_0\in A$, and its stationary probability is $\rho$. Let $R$ be the number of consecutive inside vertices starting at an entrance, under the conditional law of an entrance at zero. Counting all positions of each visit gives
```math
 \mathbb E_{\rm ent}R=1/b_q,\qquad
 \frac{\mathbb E_{\rm ent}(R-m)_+}{\mathbb E_{\rm ent}R}
    =\Pr(X_0,\ldots,X_m\in A\mid X_0\in A).
 \tag{2}
```
By (1) the second quantity is $o(1)$ at $m=\lceil(1+\epsilon)L\rceil$. Let $\epsilon\downarrow0$ and use the first identity to conclude $\mathbb E_{\rm ent}|R/L-1|\to0$.

Under the uniform law in $A$ the visit length is length-biased and its position is uniform among the $R$ positions. The mean absolute convergence just proved implies the length-biased $R/L$ converges to one in probability. Write $U$ for the number of steps since entrance and $V$ for the number through the first outside vertex. Thus $U+V=R$, and $(U/L,V/L)$ converges in law to $(Y,1-Y)$ for uniform $Y\in[0,1]$. Conditional on $X_0=z$ the past and future are independent. Glue two conditionally independent pasts to a single future. Their ages divided by $L$ differ by $o(1)$ in probability, since each age plus the same future residual tends to one. Taking $h(z)$ to be a conditional median of $\min(1,U/L)$ for the fair walk proves $U/L-h(X_0)\to0$ in probability. Indeed the probability of deviating from the median by more than a fixed amount is at most twice the probability that two independent conditional draws differ by more than that amount.

The same $h$ works at every allowed bias. Splice a stationary fair past to an independent biased future at a uniform starting vertex. The marginals of $U/L$ and $V/L$ conditional on $X_0\in A$ still converge to uniform. For integers $s,t\ge0$,
```math
 \Pr(U\ge s,V>t\mid X_0\in A)\le
   \sup_z\Pr_z(X_{s+t}\in A),
```
using the spliced schedule and stationarity of each one-time marginal. If $U/L+V/L>1+2\epsilon$ and neither exceeds $(1+\epsilon)L$, a fixed mesh of width below $\epsilon/4$ supplies such a pair $s,t$ with $s+t\ge(1+\epsilon)L$. The exceptional marginal tails vanish. Equation (1) thus gives an upper limit of one for the sum, in probability after letting $\epsilon\downarrow0$. Every subsequential joint limit has marginals of mean $1/2$, so their sum equals one almost surely. This identifies the biased residual by the same $h$. The homogeneous biased past then has age $h(X_0)L+o_{\Pr}(L)$ by its visit length. In particular for $0<u<1$, a path from a uniform inside position survives another $\lfloor uL\rfloor$ steps with probability tending to $1-u$. Conditional on surviving, its height increases by $u+o_{\Pr}(1)$, since its age increases by exactly that many steps and both endpoint errors vanish by stationarity.

## Poisson entrances after the short visits

There is a mixing time $M=(\log p)^{O(1)}$ after which every transition probability is $(1+o(1))/p$, uniformly over starting and ending vertices and all indicated biases. One proof uses the minimal polynomial $P$, its coefficient norm $A_P\le 2^d e^H$, and $B_P=\prod_\sigma(1+|\sigma\alpha|)\le2^d e^H$. Every nonzero additive character has a phase of distance at least $1/(2A_P)$ from an integer in each consecutive block of length $d+1+\lfloor(\log p+(d-1)\log B_P)/H\rfloor$. Otherwise its lifted nearest-integer phases have no nonzero $P$-carry and the carry injection identifies it with the zero character. Each such block gives a contraction at most $\exp[-c/A_P^2]$ for all the allowed biases. Multiplying blocks and summing over the fewer than $p$ characters proves the mixing claim. At $x=2$ the fair word projected from a consecutive interval gives relative error at most $p/2^M$. [Carry injection in an ideal quotient](../2026-12-09/when-one-binary-word-mixes-in-all-simultaneous-ideal-quotients.md#the-recurrence-carries-identify-a-character)

Let $D=\lfloor p^{(1-\theta)/2}\rfloor$. From **any** start, the probability of hitting $A$ between $m=\lceil(1+\epsilon)L\rceil$ and $3D$ is at most $M p^{-c_\epsilon}+O(Dk/p)=o(1/L)$, by (1) up to $M$ and mixing thereafter. Choose $\epsilon<1/10$ with $(1+\epsilon)\theta<1$.

At a stationary exit edge indexed by its last inside vertex, the lengths of the preceding and the next visit each have the entrance-conditioned distribution of $R$. This follows by matching visits to their last vertices and then to the next visits, preserving their stationary intensities. With conditional probability $1-o(1)$ both lengths exceed $0.8L$. On this event a short outside gap of at most $2D$ implies the vertex $\lfloor L/2\rfloor$ steps before the exit edge lies in $A$ and the next visit intersects the window $[m,3D]$ measured from this earlier vertex. By the Markov property their joint *unconditional* probability is at most $(|A|/p)o(1/L)$. Dividing by the exit intensity $\rho\sim |A|/(pL)$ proves that under the exit-conditioned law a gap at most $2D$ has probability $o(1)$. Matching visits to exits gives the same bound at an entrance for another entrance within $2D$.

On the scale $1/\rho$, take windows of length $D$ separated by gaps of $M+1$ steps. In any one such window the mean entrance count is $D\rho$, and the excess of that count over its positive-count indicator has mean $o(D\rho)$. Indeed all but the last entrance are followed by another within $D$, so the preceding short-return estimate applies by stationarity. Discarding the gaps costs $O(M/D)$ expected entrances on a bounded rescaled interval, and the incomplete last block costs $O(D\rho)=o(1)$. Conditional on the outcomes of the preceding windows, the probability of an occupied window is $(1+o(1))D\rho$ uniformly, since the intervening mixing gap gives a relative pointwise estimate for the vertex before the first potential entrance. Using independent uniforms to generate these conditional indicators couples them to independent Bernoulli variables of parameter $D\rho$ with expected mismatch $o(1)$ on any bounded rescaled interval. The mesh $D\rho$ tends to zero. The independent indicators converge to the rate-one Poisson process, which proves the assertion.
