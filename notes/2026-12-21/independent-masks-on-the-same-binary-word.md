# Independent masks on the same binary word

## How many observations suffice

Fix a set $I$ of $m\ge1$ positions in $[0,n)$, starting at zero. For the **same** binary word $X=(X_i)_{i\in I}$ make $q$ observations

~~~math
                Y_j=\sum_{i\in I} A_{ji} X_i x^i,\qquad
                1\le j\le q .
~~~

The mask matrix $A$ is revealed. Its entries are independent bits with arbitrary inclusion probabilities in $[\eta,1-\eta]$, where $0<\eta\le1/2$. They are independent of the pair $(X,Z)$, where $Z$ is any finite side information. The bits of $X$ may be arbitrarily dependent. Write $Y=(Y_1,\ldots,Y_q)$. All entropies are in nats.

Use a positive scale $\sigma\to0$ with $\eta/\sigma\to\infty$, in either setting below.

* At a nontorsion algebraic unit $x$ with $H=\ln M(x)\to0$, take $\sigma=H$. The readings are in $\mathbb Z[x]$. The same results apply to any reduction preserving binary equalities on $I$.
* At an odd $n$-bit prime $p$ and any $x$ of order at least $n$ in $\mathbb F_p^\times$, take any positive $\sigma\le\gamma$, where the [local cutoff](../2026-12-20/a-sharp-upper-bound-for-layer-energy-on-every-set-of-powers.md#an-estimate-at-every-prime) is

~~~math
 \gamma=\min\left(\{1/100\}\cup
   \left\{\ln M(\beta): \beta\text{ a nontorsion algebraic unit},
       \ \deg\beta\le n/20,\ P_\beta(x)=0\bmod p\right\}\right).
~~~

Here $P_\beta$ is the minimal polynomial. There is no hypothesis on the degree in the first setting or on finding a lift in the second.

For fixed $0\le\alpha\le1$ with $\alpha\ln2<\liminf q\sigma$, we prove

~~~math
 \boxed{\displaystyle
      \mathsf H(Y\mid A,Z)
            \ge \alpha\,\mathsf H(X\mid Z)-m e^{-c\eta/\sigma} .}      \tag{1}
~~~

The constant $c>0$ depends only on the strict margin. The same inequality holds for collision entropy, using minus the log of the mean conditional collision probability. In particular, for $\liminf q\sigma>\ln2$, the conditional entropy $\mathsf H(X\mid Y,A,Z)$ is at most $m e^{-c\eta/\sigma}$. The side information can consist of the entire history of earlier readings and masks. Thus the estimate still applies to an arbitrary posterior law when fresh independent masks are used.

There are also statements on distances and exact injectivity.

* If $\liminf q\sigma>\ln2$, for any word chosen before the masks, every competitor with the same readings differs in at most $m e^{-c\eta/\sigma}$ positions, except with probability $O(e^{-c\eta/\sigma})$.
* If $\liminf q\sigma>\ln3$, except with probability $O(e^{-c\eta/\sigma})$, one can delete at most $m e^{-c\eta/\sigma}$ positions to make the readings injective on **all** remaining binary words. In particular the original map is injective with probability tending to one if $\ln m\le c'\eta/\sigma$ for sufficiently small fixed $c'>0$.

The masks may thus have vanishing density, for instance all inclusion probabilities equal to $\sqrt\sigma$. The assumption $\eta/\sigma\to\infty$ is necessary for vanishing proportional loss at bounded $q\sigma$ if the inclusion probabilities are all $\eta$. Indeed each position is missed by every observation with probability $(1-\eta)^q$. For uniform bits with no side information,

~~~math
               \mathsf H(X\mid Y,A)\ge m(1-\eta)^q\ln2
                           \ge m e^{-2q\eta}\ln2 .
~~~

The missed bits stay uniform even after fixing the other bits. Thus for $q\sigma$ bounded and strictly above $\ln2$ the exponential order of the loss in (1) is sharp up to constants in the exponent. The constant $\ln3$ for simultaneous injectivity is a sufficient bound only.

## A pressure bound on every set of positions

Use a Haar character of the additive group of the readings and denote its value in turns at $x^i$ by $y_i$. Write $e(y)=\exp(2\pi\mathrm i y)$ and $b_i=\Re e(y_i)$. We first verify, uniformly for all $J\subseteq I$,

~~~math
                  \ln\mathbb E\exp\left(\sigma\sum_{i\in J}b_i\right)
                                 \le o(1)\sigma |J| .                \tag{2}
~~~

At a unit the [variable tilt inequality (7)](a-pressure-lower-bound-for-the-cost-of-a-shifted-difference.md#variable-tilts-by-sorting) at tilts $H\mathbf1_J$ gives $|J|P_{\cos}(H)$, which suffices by the [critical pressure estimate](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement). For reductions preserving binary equalities it suffices to work throughout at the unit. For each mask the partition of all input words into fibers stays unchanged.

At the prime fix $0<\epsilon<1$ and take $t=(1-\epsilon)\sigma$. For every $J$ the mean of $\prod_{i\in J}(1+t b_i)$ is positive. Under these weights the absolute expectation of any nonconstant character is at most the [masked difference ratio](../2026-12-20/the-sharp-lower-side-for-all-masked-differences-at-full-prime-width.md#the-inverse-bound-at-full-width) $R(t)$, by expanding the factors with coefficients $1,t/2,t/2$ and setting all other site parameters to zero. We have $R(t)=o(1)$. Indeed a fixed lower bound would give by (1) there a nontorsion unit reducing to $x$ of degree $o(n)$ and log measure at most $(1+o(1))t<\sigma$, contrary to $\sigma\le\gamma$. Here $n$ can be taken tending to infinity, since on bounded lengths the assertion follows by continuity at zero.

Insert the factors one at a time. Each insertion multiplies the mean by at most $1+tR(t)$. Since $t b_i\le\ln(1+t b_i)+O(t^2)$ for small $t$, the log moment at $t$ is at most $|J|(tR(t)+O(t^2))$. Raising $t$ to $\sigma$ costs at most $\epsilon\sigma|J|$. Letting $\epsilon$ decrease proves (2). In particular one may use $\sigma=c_0(\ln\ln n/\ln n)^3$ at every sufficiently large prime with sufficiently small absolute $c_0>0$, by the [degree bound on the log measure](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md), which gives $H^{-1/3}\ln(1/H)\ll\ln n$ at small $H$ for all units in the local cutoff.

## A small set determining all possible positions

For $S\subseteq I$ define

~~~math
     w_i=|1-\eta+\eta e(y_i)|,\qquad
     G(S)=-\ln\mathbb E\prod_{i\in S}w_i .
~~~

This is finite by positivity near the trivial character and is nondecreasing under inclusion. For any fixed vector $v$ of entries $0,\pm1$ supported exactly on $S$, the probability of
$\sum_i A_{ji} v_i x^i=0$ is bounded by $e^{-G(S)}$. Indeed integrate its characteristic function and take absolute values. Each factor of inclusion probability $a$ has squared modulus $1-2a(1-a)(1-b_i)\le w_i^2$. Independence of the rows bounds the survival probability of $v$ by $e^{-qG(S)}$.

Fix a small constant $\epsilon>0$. Starting at $T=\varnothing$, add positions from $S$ while some addition increases $G$ by at least $\epsilon\eta$, breaking ties deterministically. At termination

~~~math
   |T|\le G(T)/(\epsilon\eta),\qquad
   T\subseteq S\subseteq U(T):=T\cup
         \{i\in I\setminus T:G(T\cup\{i\})-G(T)<\epsilon\eta\}.
~~~

The key point is that the one set $T$ controls all of $U(T)$, even positions outside $S$. Give Haar measure the density $e^{G(T)}\prod_{i\in T}w_i$. Its relative entropy against Haar is at most $G(T)$. On $J=U(T)\setminus T$ each $w_i$ has tilted mean greater than $e^{-\epsilon\eta}$, so $1-b_i$ has tilted mean at most $2\epsilon$ by

~~~math
                  1-w_i\ge(1-w_i^2)/2
                     =\eta(1-\eta)(1-b_i).
~~~

Apply the relative entropy inequality with $\sigma\sum_{i\in J} b_i$ and use (2). This gives

~~~math
 G(T)\ge (1-2\epsilon-o(1))\sigma |J|,\qquad
 |U(T)|\le\left(\frac{1}{1-2\epsilon-o(1)}
                   +\frac{\sigma}{\epsilon\eta}\right)\frac{G(T)}{\sigma}.
                                                                         \tag{3}
~~~

In particular for any fixed $\beta\ge0$ with $\beta<\liminf q\sigma$, choosing $\epsilon$ small enough first gives

~~~math
 \boxed{\displaystyle
       \sum_T \exp\big(\beta |U(T)|-qG(T)\big)
                  \le (1+e^{-c\eta/\sigma})^m .}                      \tag{4}
~~~

Here and below the sum is over distinct possible terminal sets, including the empty set. Indeed the exponent is at most $-c_1G(T)/\sigma\le-c_1\epsilon\eta|T|/\sigma$. Sum this bound over all subsets of $I$. The estimate charges the choices of $T$ at their actual size, including when $G(T)$ is much smaller than $m\sigma$.

## Correlated inputs and conditioning

For a fixed input law $\nu$, let $\nu_A$ be the law of $Y$ after fixing the matrix. Write $Y(a)$ for the readings of an input word $a$. For a possible terminal set $T$ partition the words into classes $D$ by equality off $U(T)$. Each class has size at most $2^{|U(T)|}$. Two words whose difference support leads to $T$ are in the same class, and their readings agree with probability at most $e^{-qG(T)}$.

For Shannon entropy use

~~~math
 \begin{aligned}
  \mathbb E_{A,X}\frac{\nu_A(Y(X))}{\nu(X)^\alpha}
     &\le \sum_T e^{-qG(T)}
             \sum_D\nu(D)\sum_{\substack{a\in D\\\nu(a)>0}}\nu(a)^{1-\alpha}
     \\ &\le \sum_T e^{-qG(T)}2^{\alpha |U(T)|}.
 \end{aligned}                                                       \tag{5}
~~~

Indeed the inner sum is at most $|D|^\alpha\nu(D)^{1-\alpha}$ by concavity, with empty classes omitted. Apply (4) with $\beta=\alpha\ln2$. Taking logarithms and using Jensen gives (1) for this input law. The bound is uniform, so we may condition on $Z$ and then average. In fact except with probability at most $e^{-u}$ over the matrix, the mean posterior output entropy $\mathsf H(Y\mid A=a,Z)$ at $a=A$ is at least $\alpha\mathsf H(X\mid Z)-m e^{-c\eta/\sigma}-u$. This follows by Markov on (5) averaged over $Z$ and Jensen at fixed matrix.

For collision entropy put $K(\nu)=\sum_a\nu(a)^2$. The same grouping gives

~~~math
 \mathbb E_A K(\nu_A)\le
       \sum_T e^{-qG(T)}\sum_D\nu(D)^2
       \le K(\nu)^\alpha\sum_T e^{-qG(T)}2^{\alpha |U(T)|}.
~~~

The class sum is bounded by both one and $2^{|U(T)|}K(\nu)$, the latter by Cauchy–Schwarz. Interpolate these bounds. Averaging first over $Z$ works by concavity of the power $\alpha$, which proves the claim about conditional collision entropy. Markov gives the same fixed-matrix exception estimate for this entropy.

## Distances between competing words

For one prescribed word, each difference support gives just one competitor obtained by flipping that support. For simultaneous injectivity we must consider all signed differences, with $2^{|S|}$ choices of signs on a support $S$. Write $b=1$ in the first case and $b=2$ in the second. For any fixed $v>0$ with $\ln(1+b e^v)<\liminf q\sigma$, (4) gives

~~~math
 \begin{aligned}
   \mathbb E\sum_{\text{surviving differences}}e^{v|S|}
        &\le \sum_T e^{-qG(T)}\sum_{S\subseteq U(T)} (b e^v)^{|S|}
         \le (1+e^{-c\eta/\sigma})^m .
 \end{aligned}                                                       \tag{6}
~~~

This includes the zero difference once. Set $a=m e^{-c\eta/(2\sigma)}$. Subtract one for the zero difference. The probability of a nonzero survivor on at least $a$ positions is at most

~~~math
       e^{-va}\left(\exp(m e^{-c\eta/\sigma})-1\right)
        \le a e^{-c\eta/(2\sigma)}
                    \exp\big(-(v-e^{-c\eta/(2\sigma)})a\big)
        \ll_v e^{-c\eta/(2\sigma)} .
~~~

This proves the distance bound even for $a<1$. For uniform injectivity delete the support of a longest surviving signed difference. A further nonzero difference on the remaining positions would add to it on disjoint support to give a longer survivor. This proves the second assertion, with a decreased $c$.

## The exact information rate on a long interval

Take $I=[0,n)$ at a nontorsion unit with degree $d$ satisfying $d\ln(6n)=o(nH)$ and $H\to0$. Use independent uniform input bits and no side information. If $qH\to\rho\in[0,\infty]$, then in probability over the masks

~~~math
 \boxed{\displaystyle
       \frac1n\mathsf H(Y\mid A=a)\Big|_{a=A}
             =\min(\rho,\ln2)+o(1).}                                 \tag{7}
~~~

This holds as well for collision entropy and log support, with exponentially small exceptional probability in $n$ at every fixed tolerance. For the lower bound take $\alpha$ in (1) up to $\min(1,\rho/\ln2)$ by a limit from below, using the fixed-matrix estimate. For $\rho=0$ use nonnegativity. For the upper bound there are at most $2^n$ input words. Each row takes at most $\exp(nH+O(d\ln(6n)))$ values by the [embedding count](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget). Multiply these bounds over the rows when $\rho$ is finite. The same argument applies at every reduction of the unit to an $n$-bit prime. In fact a nonzero binary difference at the unit has absolute norm at most $n^d e^{nH}<p$, so cannot vanish at the reduction.

For example, if $q_1H\to\rho_1$ and $q_2H\to\rho_2$ for $q_1\le q_2$ successive prefixes of the same observations, the conditional Shannon entropy of the new readings given all earlier readings, at a typical fixed matrix, is

~~~math
          n\big(\min(\rho_2,\ln2)-\min(\rho_1,\ln2)\big)+o(n)
~~~

by subtraction. The thresholds here concern independent masks observing **one** unknown word, so they are distinct from the [single reading on a sparse cluster sample](low-weight-relations-in-clusters-of-random-positions.md#sampling-a-cluster-at-each-start).

## Sparse rows and the first observation of each bit

At smaller row densities the unobserved positions can account for a positive fraction of the whole word. In one range they describe the entire first-order loss. This part works in either arithmetic setting with $M=m\sigma\to\infty$. It has a different sampling assumption, and does not require $\eta/\sigma\to\infty$.

Independently at each position choose the index of its first observing row, with common probabilities $p_1,\ldots,p_q$, allowing the position to remain unobserved with probability $p_0=1-\sum_j p_j$. Let $C$ be the set of observed positions. After the first one, later entries of each column may be filled arbitrarily with zeros and ones. Keep the matrix independent of $(X,Z)$ for the information statements.

If $\limsup\max_j p_j/\sigma\le1/\ln2$, then with probability tending to one **every fiber on the observed positions** has size $\exp(o(m))$ or less. In particular

~~~math
 \boxed{\begin{aligned}
 \mathsf H(Y\mid A,Z)&=\mathsf H(X_C\mid A,Z)+o(m),

 \\ \mathsf H(Y\mid A=a)\Big|_{a=A}
      &=(1-p_0)m\ln2+o(m)
       \quad\text{in probability for a uniform word}.
 \end{aligned}}                                                       \tag{8}
~~~

The second estimate holds also for collision entropy and log support at a fixed typical matrix. If $\limsup\max_j p_j/\sigma\le1/\ln3$, then with probability tending to one deleting $o(m)$ positions from $C$ makes the readings injective there.

For independent entries of common probability $\eta$, the first observation has probabilities $p_j=\eta(1-\eta)^{j-1}$. Thus (8) holds through $\limsup\eta/\sigma\le1/\ln2$, with $p_0=(1-\eta)^q$ and no upper bound on $q$. It also holds if every position is assigned to one uniform row and $\liminf q\sigma\ge\ln2$. The latter design observes every bit exactly once.

To prove the assertions let $V_j$ be the set first observed in row $j$. For any set $V$ let $F(V)$ be the maximum fiber size for a single binary sum on $V$, and let $D(V)$ be the smallest number of deletions making those sums distinct. Once all the bits in the earlier $V_l$ are given, the constraint at row $j$ is just one prescribed sum on $V_j$. Hence the maximum fiber on $C$ is at most $\prod_j F(V_j)$. Deleting at most $\sum_j D(V_j)$ positions suffices for injectivity, by successive decoding.

Write $V(p)$ for an independent mask of density $p$. At $`p_*=\sigma/\ln2`$ the [single-row largest fiber theorem (2)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#the-largest-mass) gives $`\mathbb E\ln F(V(p_*))=o(M)`$. At $`p_*=\sigma/\ln3`$ the [single-row deletion theorem (1)](distinct-sums-after-deletions-up-to-the-logarithm-of-the-difference-alphabet.md#a-bound-at-every-prime) gives $`\mathbb E D(V(p_*))=o(M)`$. Indeed take the corresponding fixed size $`\lfloor mp_*\rfloor`$ on a random ordering and couple to the binomial size. Both costs are bounded by the set size and change by at most one on adding a site, since the fiber size at most doubles and the new site can be deleted. Thus convergence at fixed size passes to expectations, and the size fluctuation costs $O(\sqrt M+1)$.

For either cost $f=\ln F$ or $D$ this yields, uniformly for $`0<p\le(1+o(1))p_*`$ at its corresponding threshold,

~~~math
                         \mathbb E f(V(p))=o(mp).
~~~

For $p$ just above $`p_*`$ use the one-site bound again. For $`p\le p_*`$ make $`\lfloor p_*/p\rfloor`$ disjoint masks of marginal density $p$ by assigning each site independently to at most one of them. Complete their union to a mask of density $`p_*`$ with the leftover probability. Both costs are superadditive on disjoint sets. For fibers multiply the numbers of choices in maximizing fibers. For deletions each part separately must be injective after deletion. The claimed estimate follows since $`\lfloor p_*/p\rfloor\ge p_*/(2p)`$.

The individual sets $V_j$ have these marginals, so the expected sum of the applicable costs is $o(m)$ since $\sum_jp_j\le1$. This proves the fiber and deletion conclusions by Markov. At a fixed matrix the entropy of the observed bits given the readings is at most the log maximum fiber on $C$, even with side information. For a uniform word $|C|=(1-p_0)m+o(m)$ in probability, and every output has probability at most $2^{-|C|}\prod_j F(V_j)$. These facts give (8) and the remaining entropy and support assertions.

## The remaining gap

For ordinary subset sums the missing step is a bound with an absolute number of readings. Indeed if $q$ is fixed and the readings are injective after deleting $o(n)$ positions, the ordinary binary support has size at least $2^{(n-o(n))/q}$ since every individual reading belongs to it. Our sufficient number is proportional to $1/\sigma$. At units with $H\to0$, even observing independent masks on one word needs order $1/H$ readings to recover a positive fraction of its entropy by (7). The proof does not rule out such units.
