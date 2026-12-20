# How far the four supports of an energy identity spread under shifts

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, and $x$ have order at least $n$ modulo $p$. Call $A\subset[0,n)\cap\mathbb Z$ successful if it can be split into two parts of equal size with the same sum of powers $x^i$ modulo $p$. Write $g_j$ for the number of successful $j$-sets and $l$ for the first even $j$ minimizing $(1+g_j)/(1+\binom nj)$ over even $2\le j\le n$. Let $\mathcal G$ be the successful $l$-sets.

An energy identity is an ordered quadruple $(A,B,C,D)\in\mathcal G^4$ such that

~~~math
              \mathbf1_A+\mathbf1_B=\mathbf1_C+\mathbf1_D
                         \qquad\text{in }\mathbb Z^n.
~~~

For a family $\mathcal H$ let $E(\mathcal H)$ count these identities with all four entries in $\mathcal H$. We use ordinary integer translates of sets of exponents. A successful set stays successful after a shift by $s$, since the common sum is multiplied by $x^s$. The translated positions may extend beyond the original interval.

Under failure of uniform growth, a class of successful sets whose relative size has exponential base $e\ln2/2=0.94208\ldots$ carries almost all the energy. This is the smallest possible base. Equations (1) and (16) give a separation using just $\lfloor n/l\rfloor$ common shifts. Equation (13) gives the sharp rates for larger numbers of shifts, leading to [a test counting only individual sets](#a-family-carrying-almost-all-the-energy).

## A common set of short shifts

Put $w=\lfloor l^2/n\rfloor$, $m=\lfloor n/l\rfloor$. For any $m$ distinct shifts $S\subset[0,w)\cap\mathbb Z$ let

~~~math
             \mathcal G(S)=\{A\in\mathcal G:3|A+S|\lt n\}.
~~~

Here $A+S$ is the union of the translates $A+s$. We have $lm\sim n$ when $l=o(n)$. The following test requires a loss of just a **constant fraction** of the energy.

**Theorem.** If uniform exponential growth fails, on the [sequence of long prime reductions](the-rarest-even-size-and-the-value-of-the-return-polynomial.md#the-value-at-one-half) there is a single deterministic $S$ as above with

~~~math
                  \boxed{\displaystyle
                 E(\mathcal G(S))=(1-o(1))E(\mathcal G).}             \tag{1}
~~~

In particular it suffices to prove that, whenever $p$ is sufficiently large, $l<\rho n$ and $E(\mathcal G)>0$, every such $S$ satisfies $2E(\mathcal G(S))\le E(\mathcal G)$, for some fixed $\rho>0$. This test is also necessary for some $\rho$, since uniform growth forces $l\gg n$ by the [rarest-size theorem](the-rarest-even-size-and-the-value-of-the-return-polynomial.md#a-test-using-only-existence-of-signings). Keeping the energy identity on the original indicator vectors, the same criterion works for the sets of residues $`\{x^i:i\in A\}`$ multiplied by the $x^s$, since reducing exponents modulo the order can only decrease the union size.

The [integer energy bound with base seven halves](the-additive-energy-of-the-rarest-successful-layer.md#an-integer-inequality) may likewise restrict the left side to $E(\mathcal G(S))$ for every such $S$ and leave the right side unchanged. This follows from (1) and the limiting base $(e\ln2)^2>7/2$.

### The limiting size

On the same sequence take a uniform energy identity and put

~~~math
                   c=\frac{\ln2}{2},\qquad K=2l.
~~~

For fixed $t>0$ write $m_t=\lfloor tn/l\rfloor$. In probability, simultaneously for all four entries $X=A,B,C,D$ and their union $X=A\cup B$, we have

~~~math
    \boxed{\displaystyle
        \min_{\substack{S\subset[0,n)\cap\mathbb Z\\ |S|=m_t}}
                 \frac{|X+S|}{n}
                    \ \longrightarrow\ c(1-e^{-2q_Xt/c}),\qquad
        q_A=q_B=q_C=q_D=\tfrac12,\quad q_{A\cup B}=1 .}             \tag{2}
~~~

For each fixed $t$, a single deterministic $S\subset[0,w)$ of size $m_t$ attains all five limits in probability. In particular at $t=1$ the limits are $0.32722\ldots$ for each entry and $0.34549\ldots$ for the union. Thus for the same shifts, the four individual unions of translates each cover less than a third of the original width while together they cover more than a third. The first limit is strictly below $1/3$ using, for example, $0.693<\ln2<0.694$ and $e^3<21$. This proves (1) from (2).

## A description on a set of density $c$

We prove a more detailed statement behind (2). Use the lifting unit $\beta$ of degree $d$ and log measure $H\to0$. Thus $M=nH\sim K$ and $d\ln^2(6n)/n\le e^{-4/H}$. In particular $d/H=o(w)$, $H^{-1}\ln n=o(K)$ and $m_t=o(w)$. For a region $F\subset[0,n)\cap\mathbb Z$ set

~~~math
 \begin{aligned}
       W_F(v)&=-\ln\mathbb E_\chi\exp\left(
                 -v\sum_{i\in F}(1-\Re\chi(\beta^i))\right),
       \\ h_j(F,S)&=\#\{s\in S:j-s\in F\},
       \\ Q_q(F,S)&=\frac1n\sum_{j\in\mathbb Z}
             \left(1-\exp\left(-\frac{qK}{cn}h_j(F,S)\right)\right)
 \end{aligned}
~~~

with Haar characters of the additive group of the unit. The [critical pressure bound (1)](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement) gives $W_F(H)\ge H|F|-o(K)$ uniformly by Fourier positivity on adding missing sites. Put $r=1/c=2/\ln2$, so $2<r<3$.

For fixed $t>0$, with probability tending to one one can choose $F$ so that

~~~math
 \boxed{\begin{aligned}
       |F|&=cn+o(n),\qquad W_F(rH)=H|F|+o(K),
       \\ \frac{|X+S|}{n}&=Q_{q_X}(F,S)+o(1)
          \quad\text{for all five }X\text{ and all }S\subset[0,n)
                           \text{ with } |S|\le m_t .
 \end{aligned}}                                                      \tag{3}
~~~

In particular the shifts in the last line can be chosen **after seeing the identity**. In fact the probability of failure at any fixed positive tolerance on the normalized errors in (3) is exponentially small in $K$. We prove this by showing that every class of identities of relative size at least $e^{-o(K)}$ contains members satisfying (3), allowing passage to subsequences.

## Fixing doubled sites and a common target

Write $J=A\cap B=C\cap D$ and let $V$ be the set of sites of multiplicity one. Thus $|V|=k=K-2j$ where $j=|J|$. Start with such a class. We may retain $e^{-o(K)}$ of the total energy while fixing $J$ with

~~~math
                     j\ln(n/K)=o(K).                                 \tag{4}
~~~

Indeed the [estimate counting doubled coordinates](the-additive-energy-of-the-rarest-successful-layer.md#counting-coordinates-equal-to-two) shows that any fixed positive fraction of doubled sites loses $\exp(-\omega(K))$. For $j=o(K)$ the bound there relative to the energy is at most
$\binom nj(H/2)^{2j}\exp(o(K))$. One may first choose a value of $j$ contributing at least a fraction $1/(l+1)$ of the class and pass to a convergent subsequence of $j/K$. Since $\ln\binom nj\le j\ln(n/K)+j\ln(eK/j)$, this forces (4) and $\ln\binom nj=o(K)$. Now choose one $J$.

By [the concentration of energy on large coefficients (4)](the-additive-energy-of-the-rarest-successful-layer.md#from-the-moment-sum-back-to-its-coefficients), we can first discard identities having fewer than $2^K e^{-o(K)}$ ordered pairs for their sum vector, choosing the error to decrease sufficiently slowly. As in the doubled-coordinate argument there is a target $y$ consisting of a sum at the unit and an integer balance such that the number $T_y(V)$ of full signings with that target satisfies

~~~math
                       \ln T_y(V)\ge cK-o(K).                         \tag{5}
~~~

Indeed the ordered pair count is at most $4^j$ times the square of the largest signing count at one of the targets obtained by fixing the two signings on $J$ and adding or subtracting. The target can be fixed as well, at cost at most a factor $2\cdot4^j$.

Choose a uniform identity in the remaining class. Write $U$ for the sequence of the $k$ sites of $V$ in an independent uniform order, and $L_i$ for the two bits indicating which member of each ordered pair uses the site $U_i$. For fixed $J$ these data recover the identity. We have

~~~math
 \begin{aligned}
         \mathsf H(U)&\ge k\ln(cn)-o(K),
         \\ \mathsf H(L_1,\ldots,L_k\mid U)&\ge k\ln4-o(K).
 \end{aligned} \tag{6}
~~~

To see this, the [energy limit (1)](the-additive-energy-of-the-rarest-successful-layer.md#an-integer-inequality) gives
$\ln E(\mathcal G)=\ln\binom nK+K\ln c+K\ln4+o(K)$ by Stirling. Thus (4) gives the lower bound $k\ln(cn)+k\ln4-o(K)$ for the joint entropy after adding $\ln(k!)$. For the upper bound on $\mathsf H(U)$, apply [the target moment bound (3)](the-additive-energy-of-the-rarest-successful-layer.md#a-moment-bound-uniform-in-the-target) at order $r$ to (5). The number of possible $V$ has log at most

~~~math
      k\ln(2/H)+k\big((r-2)\ln2-\ln(r/2)-rc\big)+o(K)
                      =\ln\binom nk+k\ln c+o(K).
~~~

This proves both lines of (6).

## Equality in the short block entropy bound

On these ordered sites independently draw three uniform signings of target $y$ given $V$. Write $W_i$ for the full letter, with site and three signs, and $W^{(a)}$ for the ordered word with the first $a$ signs retained. These extra signs are independent of the two-bit labels given $U$. We use the argument of the [real moment upper bound (5)–(10)](the-real-moments-between-one-and-three-signings.md#entropy-of-the-ordered-signings). The input law on $V$ need not be the power tilt there. Instead, with $v=r-2$, (5) here and (6) give

~~~math
 (1-v)\mathsf H(W^{(2)})+v\mathsf H(W^{(3)})
                   =\mathsf H(U)+r\mathbb E\ln T_y(V)
                   \ge k\ln(cn)+K-o(K).                              \tag{7}
~~~

Since the total deficit of the full word from $k\ln(8n)$ is $O(K)$, the exchangeable block and probe bounds apply unchanged. In detail, with the notation of that argument, given a prefix $P$ of length $b$ select the active directions of the next letter at threshold $a/n$. We use $s_i,a_i,c_{s_i},R_i,D_i$ from (7)–(10) there, now with $t=v$. There are finitely many site types. Write $\bar R,\bar D$ for the averages over all $n$ sites. The common target determines the block sum from the prefix and the suffix in each projection, just as the zero target does. Therefore the upper bound on the left side of (7), less $k\ln n$, is

~~~math
       k\mathbb E\ln(2\bar R+32a)-M\mathbb E\bar D+o(K).              \tag{8}
~~~

Here we take the errors to zero on a further subsequence, first fixing the positive threshold $a$, then choosing the block parameters as in the cited proof. We take a diagonal sequence with $a\to0$ and $b=o(K)$.

The only maximizing distribution on site types has mass $c$ on the type with all four directions active and $1-c$ on the empty type. Indeed $\bar R\le(2^{r-1}/r)\bar D$ by the pointwise inequality (10) there, strict on every partial type since $0<v<1$. Thus after division by $K$ the objective in (8) has upper limit $\ln(2^r/r)-1=\ln c+1$ and equality requires $\bar D=1$, the unique maximizer of $\ln \bar D-\bar D$. Equality is forced by (7). Compactness away from this maximizing distribution gives convergence in probability of the site proportions to it. More explicitly, as $a\to0$ the maxima off any fixed neighborhood stay separated, since distributions with $\bar R\to0$ have objective tending to minus infinity.

Let $F$ be the sites with all four directions active. Then $|F|/n\to c$ in probability. We need the next-site probability of being outside $F$ to tend to zero as well. In the proof of the one-letter bound (8) there, on the retained letters the loss from the optimum is exactly the divergence of the retained site law against weights proportional to $R_i$. Both the entropy before this optimization and its upper bound are squeezed by (7)–(8), so the expected divergence multiplied by the retained mass tends to zero. Pinsker's inequality, the $o(n)$ partial sites in probability, and the omitted mass at most $4a$ prove the assertion. By conditional exchangeability the expected number of tail sites outside $F$ is $o(K)$.

## Uniformity of the remaining positions

Write $U'$ for the last $k-b$ positions. Given $P$, their ordered law has entropy at least

~~~math
              \mathsf H(U'\mid P)\ge k\ln(cn)-b\ln(8n)-o(K)
                                   =(k-b)\ln(cn)-o(K).               \tag{9}
~~~

This follows by subtracting the prefix cost from (6). On exceptional prefixes where $|F|/n$ is far from $c$, replace $F$ by any fixed set of size $\lfloor cn\rfloor$. This still loses only $o(K)$ expected sites. Choose $\gamma\downarrow0$ so slowly that the law
$\pi_F=(1-\gamma)\mathrm{Unif}(F)+\gamma\mathrm{Unif}([0,n))$
has expected negative log likelihood on $U'$ at most $(k-b)\ln(cn)+o(K)$. Indeed an exterior site costs at most $\ln(1/\gamma)$ above $\ln n$, and on $F$ the density relative to uniform on the interval is $1/c+o(1)$. Thus

~~~math
       \mathbb E\,D(\mathcal L(U'\mid P)\Vert\pi_F^{\otimes(k-b)})=o(K).
~~~

The tail of the two-bit labels can be included using independent uniform labels in the comparison. Indeed given $U$ the prefix signs supply no information about these labels. By (6) dropping the prefix labels loses at most $b\ln4$, and conditioning on less than all the sites can only increase entropy. Hence the joint relative entropy is still $o(K)$.

### Why the region has small return cost

Given $P$, the ordered signed tail in just the first signing has entropy at least $(k-b)\ln(cn)+cK-o(K)$ on average. This follows as in (9) by applying the prefix bound to the ordered first signing using (5). Its sum at the unit has a fixed target given $P$. Set $p_i=rH$ on $F$ and $p_i=\gamma H$ off $F$, increasing $\gamma$ if necessary so that the expected number of exterior sites times $\ln(1/\gamma)$ is $o(K)$. The entropy bound for a weighted sum gives

~~~math
 \begin{aligned}
    \mathbb E\ln\mathbb E_\chi
          \exp\left(\sum_{i\lt n}p_i\Re\chi(\beta^i)\right)
       &\ge (k-b)\ln(cn)+cK-\ln((k-b)!)
                    +(k-b)\ln(rH/2)-o(K)
       \\ &=K-cK-o(K).
 \end{aligned}                                                       \tag{10}
~~~

Indeed the product of $1+p_i\Re\chi(\beta^i)$ is nonnegative for large inputs. Its Fourier coefficient at the target is bounded by its integral, in turn bounded by the exponential integral. That coefficient includes every possible ordered signed tail with weight $\prod(p_i/2)$ divided by $(k-b)!$, so the first line follows by the entropy inequality. For the last equality use $cr=1$, $k-b\sim nH$ and $c=\ln2/2$.

Dropping the terms off $F$ loses at most $\gamma M$. Since $rH|F|=K+o(K)$ this proves $\mathbb E W_F(rH)\le cK+o(K)$. The uniform lower bound at $H$ and monotonicity give $W_F(rH)=H|F|+o(K)$ in probability.

### All the shift tests

Under the independent product reference from (9), consider the tail positions with independent uniform two-bit labels. For a particular $X$, each position is used with probability $q_X$ independently. Given a set $S$ and an integer $j$, the chance that $j$ remains uncovered by their translates is exactly

~~~math
            \left(1-q_X\pi_F(j-S)\right)^{k-b}.
~~~

As $\pi_F(j-S)=O_t(1/K)$, this equals
$\exp(-q_X K h_j(F,S)/(cn))+o(1)$ uniformly in $j,S$. There are at most $2n$ possible output positions. The expected normalized union size is thus $Q_{q_X}(F,S)+o(1)$. Changing one labeled position changes that normalized size by at most $2m_t/n=O_t(1/K)$. By bounded differences each fixed positive deviation has probability at most $e^{-\Omega_t(K)}$ at fixed tolerance. There are at most $(n+1)^{m_t+1}=e^{o(K)}$ choices of $S$ even without the short-shift restriction.

The simultaneous estimates pass from the comparison law to the true tail since the expected conditional relative entropy is $o(K)$. Indeed any event of reference probability at most $e^{-\alpha K}$ has actual probability at most $(D+\ln2)/(\alpha K)$ at relative entropy $D$. Restoring the prefix and the doubled sites changes each normalized union count by at most $(b+j)m_t/n=o(1)$, here using $j=|J|$. This proves (3) on the chosen class in probability along the extracted subsequence. A class violating (3) at any fixed tolerance with probability $e^{-o(K)}$ would contradict this conclusion. Thus (3) has the asserted exponential exceptional bound.

## Shifts common to almost all quadruples

First take any $S$ of size $m_t$. The function $f(x)=1-\exp(-q_XKx/(cn))$ is concave and vanishes at zero. Since $0\le h_j\le m_t$ and $\sum_jh_j=|F|m_t$, we have

~~~math
          Q_{q_X}(F,S)\ge \frac{|F|}{n} f(m_t)
                  =c(1-e^{-2q_Xt/c})+o(1).                          \tag{11}
~~~

To attain this lower bound we need translations of $F$ agreeing on almost all sites. We recall the [shift estimate (2) and convolution bound (8)](../2026-12-19/a-common-space-of-dimension-below-the-log-count-for-tight-masks.md#counting-the-fourier-modes). Use the real orthogonal projection $\Pi$ in $\ell^2(\mathbb N_0)$ onto the span of the sequences of powers of the contracting conjugates, taking real and imaginary parts. There is a probability on the nonnegative integers

~~~math
                  \nu(i)=\frac{|(\Pi e_0)_i|^2}{1-e^{-2H}}
~~~

with mean at most $d/(1-e^{-2H})=o(w)$. For every sequence of sets with $W_F(rH)=H|F|+o(K)$, that estimate gives

~~~math
                  \sum_i\nu(i)|F\triangle(F+i)|=o(n).               \tag{12}
~~~

The proof of the cited estimate applies on the unit itself. Replace uniform prime characters by Haar characters, with the lower bound on $W_F(H)$ already proved here. In the prediction step a zero return is already zero at every contracting conjugate. The covariance and exponential moment estimates use the same Fourier products, so no lifting step is needed.

Pick a deterministic $F$ satisfying (3) for each identity where possible at a tolerance decreasing to zero sufficiently slowly. Else use an arbitrary region of the specified size. By (12) and boundedness, writing $d_i=\mathbb E|F\triangle(F+i)|/n$ over energy identities gives $\sum_i\nu(i)d_i=o(1)$. Indeed (12) holds uniformly on the good family by applying it to any sequence of worst members.

For any fixed positive integer $a$, take the sum of $a$ independent shifts drawn from $\nu$. It belongs to $[0,w)$ with probability tending to one, and the expected $d_i$ at this random shift is $o(1)$ by the triangle inequality. Its largest atom is at most $C H/\sqrt a$ with an absolute $C$. To see this directly, the largest atom of $\nu$ is at most $1-e^{-2H}$ by the projection bound. One can truncate at $w$ and normalize, changing the cap by a factor $1+o(1)$, and use the integer antichain proof of (8) in the cited estimate. For definiteness use this truncated law for all $a$ draws. It too has mean $o(w)$ and mean discrepancy $o(1)$.

Choose $a$ sufficiently large in terms of $t$. There must be at least $m_t\sim2t/H$ different integers $i$ in $[0,w)$ with $d_i=o(1)$ uniformly, since these have total probability $1-o(1)$ for a suitable vanishing tolerance. Take any $m_t$ of them for $S$. This choice is independent of the identity. In probability,

~~~math
    \sum_{j\in\mathbb Z}\left|h_j(F,S)-m_t\mathbf1_F(j)\right|
                \le \sum_{s\in S}|F\triangle(F+s)|=o(nm_t).
~~~

The Lipschitz constant of $f$ is $O(K/n)=O_t(1/m_t)$. Consequently the lower bound in (11) holds with equality up to $o(1)$ for these shifts in probability. Equation (3) proves (2).

## Exact exponential costs for many shifts

The sets compressed by a growing number of shifts can be counted sharply. We can even take every short shift at once. For $0<\alpha<1/2$ let

~~~math
   \mathcal L_\alpha=\left\{A\in\mathcal G:
         \left|A+([0,w)\cap\mathbb Z)\right|\le\alpha n\right\}.
~~~

Fix integers $`m_*`$ with $`m_*\le w`$ and $`m_*l/n\to\infty`$. For example one can take $`m_*=\lceil(n/l)^2\rceil`$ on the sequence here. Let $\mathcal U_\alpha$ consist of all $A\in\mathcal G$ for which **some** set $S\subset[0,n)$ of $`m_*`$ integer shifts satisfies $|A+S|\le\alpha n$. Thus $\mathcal L_\alpha\subseteq\mathcal U_\alpha$. For either family or any intermediate family $\mathcal H$, along the same reductions,

~~~math
 \boxed{\begin{aligned}
       \left(\frac{|\mathcal H|}{g_l}\right)^{1/l}
            &\longrightarrow e\alpha\min(1,2e^{-2\alpha}),
         \\ \left(\frac{E(\mathcal H)}{E(\mathcal G)}\right)^{1/l}
            &\longrightarrow \min(1,(\alpha/c)^2).
 \end{aligned}}                                                     \tag{13}
~~~

At $\alpha=c$ the relative size has base $e\ln2/2=0.94208\ldots$, and the energy has the full exponential rate. In particular

~~~math
          \left(\frac{E(\mathcal L_c)}{|\mathcal L_c|^2}\right)^{1/l}
                   \longrightarrow 4.
~~~

The elementary estimate $E(\mathcal H)\le4^l|\mathcal H|^2$ is sharp on this family on the exponential scale. This effect also occurs on $\mathcal L_\alpha$ for every fixed $0<\alpha<c$.

### Upper bound from a small sample of the translates

It suffices to fix $S$ of size $`m_*`$ and take a union bound, since $`\ln\binom n{m_*}\le w\ln(en/w)=o(l)`$, which follows directly from $w\sim l^2/n$ and $l=o(n)$.

Choose $\epsilon\to0$ slowly with $`\epsilon m_*l/n\to\infty`$. For each admissible $A$ start with $I=\varnothing$ and add positions of $A$ as long as some translate $i+S$ adds at least $`\epsilon m_*`$ new positions to $I+S$. Then $`b=|I|\le\alpha n/(\epsilon m_*)=o(l)`$ and $A\setminus I$ lies in

~~~math
               D=\{i\in[0,n)\cap\mathbb Z:
                     |(i+S)\cap(I+S)|>(1-\epsilon)m_*\}.
~~~

Each point of $I+S$ contributes to at most $`m_*`$ tests in the definition of $D$. Therefore $|D|\le\alpha n/(1-\epsilon)$. Enlarge this region deterministically to size $N=\lceil\alpha n/(1-\epsilon)\rceil$. The number of possibilities for $A$ is at most

~~~math
                 \sum_b\binom nb\binom N{l-b}
                           \le\binom Nl\exp(o(l)),                  \tag{14}
~~~

where the sum is over the possible sample sizes. Indeed the ratio of each term to $\binom Nl$ for $b>0$ is at most $(C_\alpha l/b)^b$ by taking the quotient of factorials.

There is also a signed estimate. Choose signs on $I$. The remaining $l-b$ signs have a fixed target at the unit. At $v=(l-b)/N$ we have $H<v<1$ eventually, since $2\alpha<1$. As in (10), the number of signed choices on the enlarged $D$ with any given target is at most

~~~math
     (2/v)^{l-b}\exp(vN-W_D(v))
         \le 2^{l-b}\binom N{l-b}\exp(-HN+o(l)).
~~~

The inequality uses Stirling, $W_D(v)\ge W_D(H)\ge HN-o(l)$, and $l=o(n)$. Multiplying by $2^b$ for the possible sample signs and summing as in (14) gives the additional factor $2^l\exp(-HN+o(l))$ in that bound. Taking the smaller bound, using $\ln g_l=l\ln(2/H)+o(l)$ and $HN/l\to2\alpha$, proves the first upper bound in (13).

### Matching counts on an initial interval

Every successful $l$-set in an initial interval of length $N_0=\lfloor\alpha n\rfloor-w$ belongs to $\mathcal L_\alpha$. On that interval $l/(HN_0)\to1/(2\alpha)>1$, so the [signability theorem (1)](transferring-independent-probes-to-two-coloured-signings.md#statement) gives the count

~~~math
          \binom{N_0}l\exp\big(-l(2\alpha-\ln2)_++o(l)\big).
~~~

Indeed unit signings and prime signings agree on this interval by the long reduction. This proves the matching lower bound.

For $\alpha\le c$ the last count is $\binom{N_0}l\exp(-o(l))$. There are at most $\binom{N_0+2l-1}{2l}$ possible sums of two indicators in this interval. Cauchy–Schwarz on representation counts gives

~~~math
     E(\mathcal L_\alpha)\ge
          \frac{\binom{N_0}l^4}{\binom{N_0+2l-1}{2l}}\exp(-o(l))
                    =4^l\binom{N_0}l^2\exp(-o(l)).
~~~

Together with $E(\mathcal H)\le 4^l|\mathcal H|^2$ and the energy limit for $\mathcal G$, this proves the second line of (13) for $\alpha\le c$. Monotonicity gives it for $\alpha>c$.

### A family carrying almost all the energy

At $\alpha=c$ the two conclusions complement each other. By (2) for every fixed $t$ there is a deterministic choice of $\lfloor tn/l\rfloor$ short shifts for which all four entries satisfy $|X+S|\le cn$ with probability tending to one. Take $t\to\infty$ sufficiently slowly by diagonalization, still with $`m_*=\lfloor tn/l\rfloor\le w`$. By (13), for these choices

~~~math
   \mathcal H=\{A\in\mathcal G:|A+S|\le cn\},\qquad
      |\mathcal H|=g_l(e\ln2/2)^l e^{o(l)},\qquad
      E(\mathcal H)=(1-o(1))E(\mathcal G).
~~~

No smaller family on the exponential scale can carry even a fixed positive fraction of the energy, by the elementary bound. For the prescribed choice of **all** shifts in $[0,w)$ equation (13) only asserts equality of the energy rates.

One finite sufficient estimate is now

~~~math
                         8^l|\mathcal L_c|^2\le7^l g_l^2              \tag{15}
~~~

at all sufficiently large inputs with $l<\rho n$ for some absolute $\rho>0$. Indeed (13) would give $4(e\ln2/2)^2\le7/2$, a contradiction. In this test we can replace $c$ by the rational $19/55<c$, since $4(19e/55)^2>7/2$. It only counts individual successful sets, thickened by an interval independent of the input multiplier once $n,l$ are known. Proving (15) or the uniform fractional energy loss following (1) remains open.

## What the same shifts do to an ordinary successful set

Already for the shifts in (1), the compressed family is exponentially rare among successful sets. For every fixed $t,\eta>0$, a uniform $A\in\mathcal G$ satisfies

~~~math
 \boxed{\displaystyle
       \Pr\left\{\min_{\substack{S\subset[0,n)\cap\mathbb Z\\|S|=m_t}}
                \frac{|A+S|}n
          \le \tfrac12(1-e^{-2t})-\eta\right\}
                    \le e^{-\Omega_{t,\eta}(l)} .}                   \tag{16}
~~~

Thus almost all energy in (1) is carried by a family whose relative size is exponentially small even if we may choose the shifts separately for each member, since $(1-e^{-2})/2>1/3$.

Suppose to the contrary that on a subsequence the exceptional sets form a class $\mathcal C$ of size $g_l e^{-o(l)}$. Choose one valid signing on each member. Start with independent Poisson counts $N_i^+,N_i^-,W_i$ at every site with means $H/2,H/2,H$ respectively. Condition the signed counts to realize one of the chosen signings exactly, using one signed count at each selected site and zero elsewhere. This event has probability

~~~math
            e^{-M}(H/2)^l|\mathcal C|=e^{-M+o(M)}.
~~~

Thus the signed positions form a uniform $A\in\mathcal C$, independently of the extra noise $W$. Write $`J=A\cup\{i:W_i>0\}`$.

We apply [the argument (5)–(7) for the union with independent noise](locating-both-lists-of-an-equal-sum-from-a-short-sample.md#separating-the-noise-from-the-positions-of-the-lists). To check the hypotheses, given the total counts $K_i=N_i^++N_i^-+W_i$ before conditioning, each label independently takes the values $1,-1,0$ with probabilities $1/4,1/4,1/2$. Our conditioning event implies zero signed sum at the unit. Its conditional probability given the totals is therefore bounded by the binary collision probability $C(J)$ on their support, by deleting repeated copies. Hence with $\mu$ the conditioned law of $J$ and $\pi$ its unconditioned product law,

~~~math
                  \mu(J)\le e^{M+o(M)}\pi(J)C(J).
~~~

Also $|J|=l+M+o_{\Pr}(M)$ and $\mathbb E|J|\le l+M$, directly from the independent noise. These facts give precisely the input to the cited argument, which uses no further property of the conditioning event. It supplies a random profile $F\in[0,1]^n$ for which

~~~math
      \mathbb E D(\mathcal L(J\mid F)\Vert\pi_F)=o(M),\qquad
              \mathbb E\sum_i\min(F_i,1-F_i)=o(n),
~~~

where $\pi_F$ is independent retention with odds $H2^{F_i}$. In particular $`D=\{i:F_i\ge1/2\}`$ has size $n/2+o_{\Pr}(n)$, by transferring concentration of $|J|$ about the reference mean $H(n+|D|)+o_{\Pr}(M)$.

Put $I=[0,n)\cap\mathbb Z$. For each $S$ of size $m_t$ use the weighted count of uncovered sites

~~~math
            Y_S(J)=\frac1n\sum_{j=0}^{2n-1}
                   e^{Hh_j(I,S)}\mathbf1_{\{j\notin J+S\}} .
~~~

Under $\pi_F$ its mean is

~~~math
 \begin{aligned}
    \frac1n\sum_j e^{Hh_j(I,S)}
         \prod_{i\in(j-S)\cap I}(1+H2^{F_i})^{-1}
       &=\frac1n\sum_j e^{-Hh_j(D,S)}+o_{\Pr}(1)
       \\ &\le 2-\tfrac12(1-e^{-2t})+o_{\Pr}(1).
 \end{aligned}
~~~

The sums here are over the same $2n$ sites. The first error is uniform in $S$ since expansion and rounding in the log cost at most $O_t(H^2m_t+(Hm_t/n)\sum_i\min(F_i,1-F_i))$ after averaging. The inequality uses (11) with $Hm_t\to2t$.

At each fixed positive tolerance, the deviation probability from this mean under the product law is at most $e^{-\Omega_t(M)}$, with constant depending also on the tolerance. Indeed changing one retained site changes $Y_S$ by at most $L=m_te^{Hm_t}/n=O_t(1/M)$. In the martingale revealing sites one by one, the centered increments are bounded by $L$ and have conditional variance at most $2HL^2$ as the retention probability is at most $2H$. Their conditional log moment at $|z|\le1/L$ is at most $4z^2HL^2$ by Taylor's inequality. Iterating and taking $z$ a sufficiently small positive or negative multiple of $M$ proves the claimed estimate. A union bound over $\exp(o(M))$ shift sets and the relative entropy comparison transfer the upper bound to the true law simultaneously in probability. Since $Y_S$ is uniformly bounded, this gives

~~~math
           \mathbb E\max_S Y_S(J)
                     \le 2-\tfrac12(1-e^{-2t})+o(1).
~~~

But given $A$, the independent noise misses every site of $(j-S)\cap I$ with probability $e^{-Hh_j(I,S)}$. Thus $\mathbb E[Y_S(J)\mid A]=2-|A+S|/n$. Taking the maximizing choice given $A$ contradicts the last inequality by the definition of $\mathcal C$. This proves (16).
