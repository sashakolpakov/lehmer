# Balanced equal sums with all gaps near the packing limit

We reach every fixed fraction below the average gap at **one exact size**. The count is over ordinary sets of positions. All positions are used, each with coefficient $+1$ or $-1$, with zero sum and zero imbalance.

The main step is to move a generating function from a collision to a choice of one of two neighbouring powers. We move one colour of positions at a time. This permits the spacing to approach the packing limit. A separate argument using translations recovers one integer coefficient.

## A single coefficient in the prime cycle

Take $n=\lceil\log_2 p\rceil$ for an odd prime $p$ and $x$ of multiplicative order at least $n$. Define

~~~math
     b=\left\lceil\log_2
           \#\left\{\sum_{i=0}^{n-1}u_i x^i\bmod p:\ u_i\in\{0,1\}\right\}
                  \right\rceil,
        \quad l=2\lceil b/2\rceil,\quad g=\lfloor(1-\delta)n/l\rfloor .
~~~

Here $0<\delta<1$ is fixed. A successful set splits into equally large halves giving the same sum of powers modulo $p$. Among the $l$-sets of positions in $[0,n)$ whose successive differences exceed $g$, let $U$ be the fraction successful. Use either ordinary differences in sorted order or impose the same restriction also on the wraparound gap.

**Theorem.** If there is no uniform exponential lower bound for the number of binary sums, there is a sequence with $l\to\infty$, $l/n\to0$ and, for every fixed $\delta$ as above,

~~~math
                  \boxed{\displaystyle -\frac1l\ln U\longrightarrow0.}       \tag{1}
~~~

In particular the number of different successful sets with the stated spacing is

~~~math
                    \left((e\delta+o(1))\,n/l\right)^l .             \tag{2}
~~~

Indeed the line count of all such sets is $\binom{n-g(l-1)}l$, and the circle count is $\frac{n}{n-gl}\binom{n-gl}l$. Use Stirling and $l/n\to0$.

For example it would suffice to prove $U\le e^{-c l}$ for some absolute $c>0$ at every sufficiently large eligible input with $l/n$ sufficiently small, just for $\delta=1/100$. This sufficient inequality remains open. The result does not say that a positive constant fraction are successful.

For a Salem lift with expanding root $e^H$, the sequence built below satisfies $l\sim nH/\ln2$. Thus the ratios of consecutive magnitudes on every counted set are bounded below by $2^{1-\delta-o(1)}$. If every ratio were at least two, the largest magnitude would exceed the sum of all preceding ones. The side of the limit in (1) matters.

## The experiment at a unit

Use a nontorsion algebraic unit $\beta$ of degree $d$, $H=\ln M(\beta)\to0$ with $M(\beta)$ its Mahler measure. For the moment take a width $N+1$, with

~~~math
             M=NH,\qquad d\ln(6N)=o(M),\qquad
                        M/k\to\rho\in(0,\ln2).
~~~

Choose a uniform $k$-set $K$ of centres in $[0,N)$ with successive gaps greater than $h$, where $h\ge2$ and $hk/N\le1-\delta_0$ for some fixed $\delta_0>0$. Line spacing suffices. At each centre $i$ we may use no term, or just one of $\beta^i,\beta^{i+1}$, with either sign. A return requires both zero sum and zero sum of signs.

We prove the following assertion. For any $\eta>0$ and $\lambda>0$, except on an event of probability exponentially small in $k$, there are at least

~~~math
             \boxed{\displaystyle
                    \exp((2\ln2-\rho-\lambda)k)}                     \tag{3}
~~~

different signed returns occupying at least $(1-\eta)k$ centres. In particular **no pair ever contributes two terms**. The [parity construction](choosing-one-of-two-neighbours-at-almost-every-position-of-a-spaced-sample.md#a-test-using-pairs-of-powers) allows a small number of such double contributions. Removing that possibility is important for the gap condition.

We first give a bound for a finite list of possible multipliers. Its use in a complex neighbourhood is related to the [one-site continuation argument](continuing-the-return-probability-through-a-complex-neighborhood.md#propagating-the-lower-bound).

## A bound with random colours and several multipliers

Colour the members of $K$ independently and uniformly with $B$ colours, where $B$ is fixed. At a centre of colour $a$, choose a zero with probability $p_a>0$. Otherwise choose one of finitely many types $j$ with probabilities $w_{aj}$, so $p_a+\sum_jw_{aj}=1$. Given type $j$ use either sign of $c_j\beta^i$ with equal probability, with $c_j\ne0$ common across the positions. These multipliers may belong to $\mathbb Q(\beta)$. The probabilities and number of types are fixed. Let $R$ be the probability of sum zero conditional on the coloured centres. One may impose additional additive equations on the digits, provided the zero word remains admissible.

Put

~~~math
         d_j=\frac1B\sum_a-\ln(1-w_{aj}),\qquad D=\sum_j d_j .
~~~

**Lemma.** If $D\ge\rho$, then for every $\epsilon>0$,

~~~math
                     R\le \exp(-M+\epsilon k)                         \tag{4}
~~~

except with probability at most $e^{-c_\epsilon k}$ over the coloured centres.

To prove this, otherwise condition on a violating family of relative size $e^{-o(k)}$ on a subsequence, sample the digits conditional on return at that configuration, and order the centres uniformly. Write $W$ for the full word of centres, colours and signed types, $\mathcal I$ for the ordered centres and colours, and $L_j$ for the number of allowed $j$-sets. Then

~~~math
 \begin{aligned}
       \mathsf H(\mathcal I)&=\ln(k!L_k)+k\ln B-o(k),
       \\ \mathsf H(W)+\mathbb E\sum_{\rm slots}\ln p(\text{digit}\mid\text{colour})
                        &=\mathsf H(\mathcal I)+\mathbb E\ln R .
 \end{aligned}                                                        \tag{5}
~~~

Here $p$ in the sum is the original digit law at the stated colour. The first line uses uniform sampling and the second follows from conditioning this law on success.

Use the [exchangeable block and common multiplier estimate (1)](choosing-one-of-two-neighbours-at-almost-every-position-of-a-spaced-sample.md#an-entropy-bound-for-a-uniform-family-of-positions). We detail the application, since averaging the colours before taking logarithms would give a different threshold. The full word has entropy at least $k\ln N-O(k)$ and a bounded number of symbols per site. Take a short prefix $P$, a short block, then a suffix of length $m$, with $k-m$ an arbitrarily small fraction of $k$. Given $P$ mark each next letter of probability at least $\alpha/N$. Put $i\in I_j$ if **any** colour gives a marked letter of type $j$ at $i$.

For each $j$ the mutual information of the full block and suffix given $P$ is at least $H\mathbb E|I_j|-\xi k$ for arbitrarily small fixed $\xi>0$. Indeed both determine the block sum given $P$, the entropy drop in the block is taken small for the full letters, and in the [independent probe comparison](transferring-independent-probes-to-two-coloured-signings.md#leaving-a-slot-available) one uses just one marked representative per site in $I_j$. Multiplication by $c_j$ preserves the entropy of these probes. All finitely many estimates use the same block. Average the lower bounds with weights $d_j/D$. This charges

~~~math
                      \frac HD\sum_j d_j\mathbb E|I_j|-\xi k .       \tag{6}
~~~

For given suffix positions and colours, the entropy of a marked digit plus the mean of its original log weight is at most

~~~math
          f_{ia}=\ln\left(1-\sum_{j:i\notin I_j}w_{aj}\right)
                \le\sum_{j:i\notin I_j}\ln(1-w_{aj})
~~~

at position $i$ with colour $a$. This is the entropy bound by the log available mass, and the inequality follows by multiplying the factors on the right. The omitted letters have conditional probability $O(\alpha)$ per slot by exchangeability. Their flags and the bounded loss on those letters cost $O(k\alpha\ln(1/\alpha))$.

Here is the averaging step for the suffix. For any bounded $f_{ia}$ fixed given $P$, we have, up to arbitrarily small errors on scale $k$,

~~~math
        \mathbb E\sum_{\rm suffix} f_{ia}
                       \le\frac{k}{NB}\mathbb E\sum_{i,a} f_{ia}.    \tag{7}
~~~

In fact the entropy of the coloured suffix given $P$ is at least $\ln(m!L_m)+m\ln B-O(k-m+1)-o(k)$ by (5) and the position count ratio in the cited block argument. Apply the entropy bound against weights $e^{\theta f_{ia}}$ on that suffix. Sum the colours first. The resulting position weights after division by $B$ are $e^{\theta g_i}$ with

~~~math
          g_i=\theta^{-1}\ln\left(B^{-1}\sum_a e^{\theta f_{ia}}\right)
                          = B^{-1}\sum_a f_{ia}+O(\theta).
~~~

Apply the [weighted spacing estimate (4)](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#concentration-of-the-positions) and divide by $\theta$. The error is $O(\theta k+(k-m+1+\ln k)/\theta)+o(k)/\theta$. Take $\theta$ small first, then $k-m$ a sufficiently small fraction of $k$. This proves (7).

Bound the prefix and block in (5) by $(k-m)(\ln N+O(1))$, and bound the suffix position and colour entropy by $\ln(m!L_m)+m\ln B$. Subtract (6) and use (7) for the remaining digit cost. The position count ratio absorbs the difference up to $O(k-m+1)$. Writing $u_j=\mathbb E|I_j|/N$, we obtain

~~~math
           k^{-1}\mathbb E\ln R
              \le -\sum_j d_j(1-u_j)
                  -\frac{M}{k}\sum_j\frac{d_j}D u_j
                        +\text{arbitrarily small error}.
~~~

Since $D\ge\rho$ and $M/k\to\rho$ this contradicts the choice of the family. As in the block estimate one can extract further subsequences throughout, taking the fixed marking threshold small before fixing the block parameters. This proves (4).

## Changing one colour at a time

Use a Haar character of the additive group generated by the powers together with a balance coordinate in $\mathbb Z$. Write $A_i$ for its angle at $(\beta^i,1)$. For each centre abbreviate $x=\cos A_i$, $y=\cos A_{i+1}$. For a small fixed $\gamma\in(0,1/2)$ set

~~~math
 \begin{aligned}
       f&=(1-\gamma)(1+x)/2+\gamma(1+y)/2,
       \\ g_t&=(1-t) f+t(x+y)/2 .
 \end{aligned}
~~~

Give each colour $a$ its own parameter $t_a$. Let $P_K(\mathbf t)$ be the integral of the product of the corresponding $g_{t_a}$ over the coloured centres, suppressing the colours in the notation. For real parameters in $[0,1]$ it is the probability of a balanced return with at most one term per pair. The probabilities of no term and the two possible offsets, before choosing a fair sign on an occupied offset, are

~~~math
           \frac{1-t}{2},\qquad
           \frac{(1-t)(1-\gamma)+t}{2},\qquad
           \frac{(1-t)\gamma+t}{2}.                                  \tag{8}
~~~

At $\mathbf t=\mathbf0$, choose one offset per centre with probabilities $1-\gamma,\gamma$, then compare two fair binary words on those positions. Their probability of agreement in sum and size, averaged over the offsets, is $P_K(\mathbf0)$. At every choice the number of possible readings is at most $e^{M+o(k)}$ by the [embedding bound](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget). Thus

~~~math
                         P_K(\mathbf0)\ge e^{-M-o(k)}.                \tag{9}
~~~

Take the path from $\mathbf0$ to the vector with every parameter $1-\tau$, changing the coordinates one after another in order. Here $\tau>0$ may be chosen arbitrarily small subject to the upper bounds below.

### Two nonnegative products

For $s\in[0,1-\tau]$ set

~~~math
  Q_\pm=(1-s)f+s\frac{1+\cos(A_i\pm A_{i+1})}{2},
                    \qquad Q'_\pm=(1-\alpha)Q_\pm+\alpha
~~~

with a fresh small fixed $\alpha>0$. We have $|g_s|\le\sqrt{Q_+Q_-}$ by Cauchy–Schwarz, since $(x+y)/2$ is the product of the two half-angle cosines. Also

~~~math
 \begin{aligned}
       \sqrt{Q'_+Q'_-}&\ge(1-\alpha)\sqrt{Q_+Q_-}+\alpha,
       \\ 1-\sqrt{Q_+Q_-}&\ge (1-s)(1-f)
                        \ge \tau\gamma((1-x)+(1-y))/2 .
 \end{aligned}
~~~

The slope of $g_s$ in $s$ has modulus at most $((1-x)+(1-y))/2$. Thus for $|t-s|\le\alpha\tau\gamma$ we retain $`|g_t|\le\sqrt{Q'_+Q'_-}`$. Multiply over the centres and apply Cauchy–Schwarz to the integral. The resulting upper bound on $|P_K|$ is the geometric mean of the integrals of the two products of $Q'_\pm$.

For either product the three multipliers in (4) are $1,\beta,1\pm\beta$, with weights

~~~math
         \frac{1-\alpha}{2}
                     \big((1-s)(1-\gamma),(1-s)\gamma,s\big).
~~~

In the balance coordinate the last type contributes $\pm2$ or zero according to which product is used and the sign. All three multipliers are nonzero. At every point of the path at least $B-1$ colours have either $s=0$ or $s=1-\tau$. Each of these has a single weight at least $(1-\alpha)(1-\max(\gamma,\tau))/2$. Consequently

~~~math
                 D\ge (1-1/B)
                    \left[-\ln\left(1-\frac{(1-\alpha)(1-\max(\gamma,\tau))}{2}
                              \right)\right].
~~~

Take $B$ sufficiently large and $\alpha,\gamma,\tau$ sufficiently small that this exceeds $\rho$. This is where the strict inequality $\rho<\ln2$ enters. Only one colour needs to mix the two endpoints substantially at any time.

Cover each segment with finitely many disks centred on it of radius $\alpha\tau\gamma/2$ in its varying parameter, with a mesh at most $\alpha\tau\gamma/2$. The bounds from the centres work on twice those radii. By (4), for each fixed $\epsilon>0$ outside an exponentially small event, throughout the complex tube of radius $\alpha\tau\gamma/2$ about each segment in its varying parameter,

~~~math
                          |P_K|\le e^{-M+\epsilon k}.                 \tag{10}
~~~

### Propagating through the corners

For any fixed $\zeta>0$, the final value is at least $e^{-M-\zeta k}$ except with exponentially small probability. Here are the details. If the value at the end of one segment is below $e^{-M-a k}$, the polynomial in the varying parameter satisfies $|P_K|\le e^{-M-a k/2}$ on a fixed small disk around that endpoint. Indeed all probabilities in (8) are bounded below by a positive constant throughout the real path. Expand as a sum over returning words and bound the complex perturbation by a factor $(1+C_{\gamma,\tau}|t-s|)^k$ relative to the real value.

Choose a disk radius $b_0>0$ sufficiently small also for the concentric disks of radius $4b_0$ to be in the tube at each point of this segment. In steps of length at most $b_0$ move back to its start. The [three-circles inequality on radii in ratio 1, 2, 4](continuing-the-return-probability-through-a-complex-neighborhood.md#propagating-the-lower-bound) and (10) bound the maximum of $e^M|P_K|$ on the next small disk by the square root of the current bound times $e^{\epsilon k/2}$. Thus after $J$ steps the value at the start is at most $\exp(-M-(2^{-J-1}a-\epsilon)k)$. Choose the next loss as $2^{-J-2}a$ and require $\epsilon$ at most that loss. At a corner use (8) again in the preceding variable. Starting with $a=\zeta$, the finitely many positive losses and radii can all be fixed before choosing $\epsilon$ small enough for all segments. The resulting strict loss at the origin contradicts (9).

The final value does not depend on the colours, so the probability assertion holds over $K$ alone. At that point each signed nonzero choice has probability at most $1/4$, and the empty choice has probability $\tau/2$. Choose $\tau<1/2$ so small that $2^k(\tau/2)^{\eta k}\le e^{-2k}$. This bounds the probability of more than $\eta k$ empty pairs. Each remaining word has probability at most $4^{-k}$. Taking $\zeta$ sufficiently small proves (3).

## Counting supports instead of signings

We need the following consequence of (3). For any fixed $\delta_0>0$ and $\epsilon,\eta>0$, if $\rho<\ln2$ is sufficiently close to $\ln2$, then except on an exponentially small event there are at least

~~~math
                            2^k e^{-\epsilon k}                       \tag{11}
~~~

different successful supports using at most one site per pair and at least $(1-\eta)k$ pairs.

For clarity we give the multiplicity estimate. Take $0<t<1$ small, then $\ln2-\rho$, the loss $\lambda$ in (3), and a cutoff $0<\eta'\le\eta$ sufficiently small. Suppose (11) fails on a family of relative size $e^{-o(k)}$. Retain the members satisfying (3) at $\eta',\lambda$. On each take a uniform signed return with at most $\eta' k$ omissions, then another uniform signing of the same support. Let $W_1,W_2$ be the uniformly ordered centres with respectively one and both sets of symbols. By the chain rule, the weighted entropy

~~~math
             (1-t)\mathsf H(W_1)+t\mathsf H(W_2)
~~~

is at least

~~~math
       \ln(k!L_k)+k\big(2\ln2-\rho-\lambda
                        +t(\ln2-\rho+\epsilon-\lambda)\big)-o(k).   \tag{12}
~~~

Indeed the mean log number of signings of the observed support is at least the entropy of the signed return minus the log number of possible supports.

For the upper bound apply the [two-signing suffix argument](choosing-one-of-two-neighbours-at-almost-every-position-of-a-spaced-sample.md) with unoccupied pairs as the only exceptional symbols. Given the short prefix, for each offset at a site let $d_1,d_2$ be the ranks of the marked first signs and marked pairs of signs there. Put $A_i=\sum d_1$, $B_i=\sum(d_2-d_1)$ over the offsets. Then $0\le B_i\le A_i\le2$. The two common multipliers $1,\beta$ allow the two rank estimates to be averaged for each projection. Thus the weighted mutual information charge is at least $(H/2)\mathbb E\sum_i(A_i+tB_i)$ up to arbitrarily small errors on scale $k$. At each available offset there are two first signs and at most one second sign given the first at rank one, at most two at rank two. The corresponding weighted symbol entropy including the offset is at most

~~~math
        \ln(2(A_i+(2^t-1)B_i))
                      \le 2\ln2-\frac{2-A_i}{2}+\frac{2^t-1}{2}B_i .
~~~

Use the right side also when $A_i=0$ by flagging omissions and unmarked symbols separately. The flags and their symbols cost an arbitrarily small fraction of $k$ by taking $\eta'$ and the marking threshold small. Apply (7) without colours to this right side. After subtracting the information charge, the bound per slot above the position cost is at most

~~~math
             2\ln2-\rho+t(\ln2-\rho)+O(t^2)
~~~

up to arbitrarily small errors, by $A_i,B_i\le2$, $\rho<\ln2<1$ and $2^t-1=t\ln2+O(t^2)$. This contradicts (12) by taking $t$ small in terms of $\epsilon$, then $\lambda$ and all errors small compared with $t\epsilon$. This proves (11). In fact the comparison works at each fixed $\rho\in(0,\ln2)$.

## A plentiful size on a finite interval

Fix $0<\delta'<1$ and $0<\rho<\ln2$ with $(1-\delta')\ln2<\rho$. At the units take

~~~math
          h=\left\lceil(1-\delta')\frac{\ln2}{H}\right\rceil,
               \qquad k=\lceil NH/\rho\rceil .
~~~

Then $hk/N$ stays bounded away from one. There is an even size $s\sim k$ at which the number $A_s$ of successful sets in $[0,N]$ with all differences between consecutive sites at least $h$ satisfies

~~~math
                 \frac{\ln A_s}{s}
                       \ge 1+\ln(N/k-h)+o(1).                        \tag{13}
~~~

Indeed take $\eta,\epsilon$ in (11) decreasing sufficiently slowly. There are at least $L_k 2^k e^{-o(k)}$ pairs of a centre set and a successful support of size $(1-o(1))k$ inside its offered positions. Keep a most frequent size $s$, losing at most a factor $k+1$. Each of the $s$ sites has at most two possible originating centres, and the other $k-s$ centres can be specified in at most $\binom N{k-s}$ ways. The spacing of centres guarantees the claimed spacing of the sites. Hence

~~~math
                A_s\ge\frac{L_k 2^k e^{-o(k)}}
                               {2^s\binom N{k-s}} .
~~~

To check the error when $N/k$ grows arbitrarily fast, put $a=(k-s)/k$. We have

~~~math
 \begin{aligned}
         \ln L_k &= k\big(1+\ln(N/k)+\ln(1-hk/N)\big)+o(k),
         \\ \ln\binom N{k-s} &\le ak(1+\ln(N/k))+ak\ln(1/a).
 \end{aligned}
~~~

Use $0\ln(1/0)=0$. The unbounded $\ln(N/k)$ has exactly the required coefficient $s$ after subtraction. This proves (13).

## Recovering a specified even size by translations

Retain one width $N+1$ at each unit, chosen large enough that $d\ln(6N)=o(NH)$. The result above applies as the units vary. We may arrange, by taking $\rho$ up to $\ln2$ sufficiently slowly at fixed $\delta'$, that

~~~math
       w=N+1+h,\qquad \frac{s}{w}>\frac{H}{\ln2},\qquad
       \frac{\ln A_s}{s}\ge 1+\ln\left(\frac{\delta'\ln2}{H}\right)-o(1).
                                                                        \tag{14}
~~~

Indeed for each fixed $\rho<\ln2$ in the allowed range, $s/(wH)\to1/\rho>1/\ln2$ and $H(N/k-h)\to\rho-(1-\delta')\ln2$. Transition to the next $\rho$ only after the strict density inequality and the desired accuracy hold. The surplus in density need not be uniform in the units.

Now hold one unit and this finite collection of $A_s$ supports fixed. There is a successful support of size $s'=2s-2$ in an interval of length at most $2(N+1)$ with the same gap condition. Take one signing on one support, translate a copy so that the first site of the copy coincides with the last site of the original, and choose the overall sign of the copy to cancel there. This is the only common site. Both equations survive and the new gap across the removed site is at least $2h$.

Since $\gcd(s,2s-2)=2$, every sufficiently large even $l$ can be written

~~~math
            l=q s+t s',\qquad 0\le t\lt s/2,\qquad q\ge0.                \tag{15}
~~~

Choose $t$ by the congruence modulo $s$ and then take $q=(l-ts')/s$. Use $q$ consecutive blocks of length $w$ and $t$ further blocks of length $2w$. In each first block choose any of the $A_s$ supports independently and in each further block take the fixed support of size $s'$. Translate each entire interval by the start of its block, preserving the offset of the first occupied site. This leaves at least $h$ empty positions at each block end. Translation preserves both equations, and the disjoint blocks recover all choices. There are at least $A_s^q$ different successful $l$-sets. They have gaps at least $h$ also across the ends of any ambient circle of length at least $(q+2t)w$.

At this fixed unit, whenever $n\to\infty$ and $l\to\infty$ through even integers with $\limsup l/n\le H/\ln2$, the construction fits for all sufficiently large $n$. Indeed $(q+2t)w\le lw/s+O(sw)$, and (14) is strict. Its log count per occupied site is at least $(1/s)\ln A_s-o_n(1)$, since the number of sites in the correction blocks is bounded at this unit. This use of arbitrarily large final widths is separate from the first choice of the block width.

## Taking the final primes

If uniform growth fails, use the [small-support lift](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#statement) and the [long reductions](the-rarest-even-size-and-the-value-of-the-return-polynomial.md#the-value-at-one-half) to take units with $H\to0$ and reductions of arbitrarily large bit length at each unit. Here are the facts needed for the order of choices.

* There are unbounded primes at which the minimal polynomial has a root. For example evaluate at sufficiently large multiples of any prescribed finite product of primes, using the constant term $\pm1$. At the root the order is at least $n$ eventually, by $`\ln p\le d\ln2+H\mathop{\mathrm{ord}}_p(x)`$ from the integral norm.
* At each fixed unit and all sufficiently large widths, the binary sum count at a reduction equals that at the unit. Indeed a nonzero difference has absolute norm at most $n^d e^{nH}<p$. Its log count is at most $nH+d\ln(6n)$ by the embedding bound. Thus $l\to\infty$ and $\limsup_n l/n\le H/\ln2$ at the fixed unit. The singletons alone give unbounded count.
* Across the units we can ensure $l\sim nH/\ln2$ by taking the final widths sufficiently large. For the reverse estimate on the log count use the [Gaussian bound at the unit](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list) with the [Gram increments](an-exponential-upper-bound-on-the-cost-of-finding-a-common-signing.md#returning-to-the-single-experiment), giving at least $n\Phi_{\pi^2/2}(H)$ with $\Phi_{\pi^2/2}(H)\sim H$.

Prepare (14) for each rational $\delta'\in(0,1)$, taking the first finitely many in an enumeration at a given stage, with that number tending to infinity. Choose the final reduction at each unit large enough to fit all the prepared constructions and to make the losses from (15) in the log count per site tend to zero. This gives a single sequence on which for every fixed such $\delta'$ the count at the prescribed $l$ with gaps at least $h$ has log per site at least $1+\ln(\delta'\ln2/H)-o(1)$.

For any fixed $\delta\in(0,1)$ take a rational $\delta'<\delta$. Then $h>g$ eventually since $l\sim nH/\ln2$. Every constructed set therefore passes the required spacing test. Comparing with the unrestricted spaced count gives

~~~math
                 0\le\limsup\frac{-\ln U}{l}\le\ln(\delta/\delta').
~~~

Let $\delta'$ increase to $\delta$. This proves (1) and (2). The construction does not take $\delta=0$ and gives no control on the speed of a simultaneous shrinking of the spare space and increase in degree.
