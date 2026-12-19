# Exact matching asymptotics at Salem cuts

For a Salem lift and sufficiently large admitting primes, the fraction of surviving matches under a random subset difference is asymptotic to a constant times $e^{-mH}$ when $mH\to\infty$ with $mH^2\to0$. The largest loss under an individual power has a different scale. The minimum of their sum over **all** lengths has order $H^{1/4}$, with an explicit constant. In particular the best choice of length in this case satisfies $mH\sim\ln(1/H)/4$.

## Statement for the integer counts

Use the [matching fractions](a-power-saving-test-using-only-matches-between-binary-subsets.md#the-finite-question) at an odd prime $p$ of bit length $n$ with multiplier $y$. Thus $N_l(a)$ counts the ordered pairs of binary words on the first $l$ powers whose values differ by $a$. Write

~~~math
 \begin{gathered}
 F_s(x)=N_s(y^{-1}x)N_{n-s}(-y^{n-s}x),\quad Z_s=\sum_x F_s(x),
 \quad Z=\sum_{s=0}^n Z_s,
 \\ L_s(a)=\sum_x\min(F_s(x),F_s(x+a)),
 \\ J(m)=\frac{\sum_{s,a}N_m(a)L_s(a)}{4^m Z},\qquad
 D(m)=\frac1Z\sum_{s=0}^n\max_{0\le i\lt m}(Z_s-L_s(y^i)).
 \end{gathered}
~~~

Suppose there are units $\beta=e^H>1$ with $H\to0$, having reciprocal conjugate $\gamma=e^{-H}$ and all other conjugates of modulus one. For each such unit work at a prime admitting reduction to $y$ under the [calibration below](#one-probability-on-the-clock-and-the-lifts), available at all sufficiently large such primes for each fixed unit. In particular the order of $y$ is at least $n$.

Write $\Phi$ for the standard normal distribution function and $`g(x)=\sqrt{2/\pi}\,e^{-2x^2}`$ for the normal density of variance $1/4$. Set

~~~math
  \kappa=g(0)\int_{\mathbb R^2}
          2\Phi(-\sqrt{x^2+z^2})g(z)\,dx\,dz,\qquad a_0=g(0).
~~~

The integral is finite and strictly positive.

**Theorem.** Whenever $m\le n$, $mH\to\infty$ and $mH^2\to0$,

~~~math
 \boxed{\begin{aligned}
            J(m)&\sim \kappa e^{-mH},
            \\ D(m)&\sim 2\Phi(\sqrt H\,e^{mH})-1 .
 \end{aligned}}                                                       \tag{1}
~~~

The restriction $mH^2\to0$ may be weakened to $mH^2\le c$ for a sufficiently small absolute $c>0$ if $`m(h_0-H)_+\to0`$, where $h_0$ is the return cost below. Consequently, with $T=\ln(1/H)$,

~~~math
 \boxed{\displaystyle
     \min_{m\ge1}(J(m)+D(m))
                       \sim 2\sqrt{\kappa a_0}\,H^{1/4}.}              \tag{2}
~~~

For every sequence of lengths with $J(m)+D(m)$ asymptotic to this minimum,

~~~math
                  mH=T/4+\tfrac12\ln(\kappa/a_0)+o(1).                \tag{3}
~~~

This is conditional on such a sequence of units. It would violate any uniform lower bound by a positive constant times $m^{-b}$ for fixed $b\lt 1/4$, even allowing the prime threshold to depend on $m$.

## One probability on the clock and the lifts

Set $\ell=n+1$. As in the [choice of admitting primes](a-power-saving-test-using-only-matches-between-binary-subsets.md#choosing-the-primes-after-the-block-length), take $p$ large enough that $n>T/(3H)$, that

~~~math
         (n+1)H+d\ln(10(n+1))<\ln p,\qquad d=\deg\beta ,
~~~

and that the cost $h_0$ per digit of a signed return of length $\ell$ satisfies

~~~math
        h_0=-\ell^{-1}\ln(N_\ell(0)/4^\ell)\le H+H^2.
~~~

This tolerance and even $e^{-1/H}$ in place of $H^2$ are available since the log of the support of native binary sums is at most $\ell H+O_\beta(\ln(\ell+1))$ by counting in the embeddings, and the collision probability is at least the reciprocal support. These conditions hold at all sufficiently large admitting primes for each unit. There are arbitrarily large such primes by taking prime divisors of values of the minimal polynomial as in the cited argument.

Use the [stationary concatenation of independent signed returns](ordinary-binary-continuations-at-a-random-cut-in-the-original-word.md#a-stationary-process-from-finite-words), with uniform phase $s$ in $\mathbb Z/\ell$ and partial reading $x$ in $O=\mathbb Z[\beta]$. The norm inequality above ensures all returns lift, the state at any given phase lifts uniquely, and $\beta^i-1$ stays nonzero for $1\le i\lt n$. It also identifies matches at every displacement that is a signed word of width at most $n$, by applying the inequality to the difference of two lifted partial words minus that displacement.

Write $\mu(s,x)$ for this joint law and $\nu(s,x)$ for its conditional law given the incoming label is zero. The labels are differences of fair bits before conditioning the words to return. Counting paths with that zero label gives exactly

~~~math
       \nu(s,x)=F_s(x)/Z
~~~

after reduction, since all allowed paths with the specified omission have the same additional multiplicity two at the omitted site. The probability of a zero incoming label is at least $1/2$ by [the autocorrelation inequality](the-exact-price-of-one-more-bit-at-every-cut-of-an-ordinary-return.md#a-square-of-four-weights). Hence $\nu\le 2\mu$. For either law $\lambda$ put

~~~math
   M_\lambda(b)=\sum_{s,x}\min\{\lambda(s,x),\lambda(s,x+b)\},\qquad
   D_\lambda(m)=\sum_s\max_{0\le i\lt m}\sum_x
                      (\lambda(s,x)-\lambda(s,x+\beta^i))_+ .
~~~

For $m\le n$ we therefore have $D(m)=D_\nu(m)$ and

~~~math
                  J(m)=\mathbb E M_\nu\left(\sum_{i\lt m}\xi_i\beta^i\right),
                                                                         \tag{4}
~~~

where the $\xi_i$ are independent with law $(1/4,1/2,1/4)$ on $-1,0,1$.

Write $q_0^-$ for the reverse zero probability. The [entropy remainder (8)](the-transition-law-on-a-finite-graph-of-carries.md#a-nonnegative-entropy-remainder) applies with the clock in the filtration and cost $h_0$ in each orientation by the two chain rules. It gives $\mathbb E_\mu(q_0^- -1/2)^2=O(H^2)$, since the fourth moment of the bias and the second moment of the occupancy error are both $O(H^2)$. Using $d\nu/d\mu=q_0^-/\mathbb E_\mu q_0^-$ gives

~~~math
    \|\mu-\nu\|_1=O(H),\qquad
          |D_\mu(m)-D_\nu(m)|\le 2\|\mu-\nu\|_1=O(H).                 \tag{5}
~~~

Indeed the error for every power at a given phase is at most twice the sum of absolute mass differences at that phase. For $J$ we will compare the two laws only on bounded displacements before averaging, since $J$ can be much smaller than $H$.

## The law of a path on compact endpoint sets

Put $X(x)=\sqrt H(x_+,-\gamma x_-)$ using the real evaluations at $\beta$ and $\gamma$. Write $X_+,X_-$ for the two **scaled** coordinates. Under $\mu$,

~~~math
             \mathbb E_\mu\|X(x)\|^2=O(1),\qquad
             X(x)\ \Longrightarrow\ \mathcal N(0,I_2/4).              \tag{6}
~~~

Indeed in the [scalar projection comparison (6)](a-power-saving-test-using-only-matches-between-binary-subsets.md#a-quantitative-comparison-for-the-scalar-projection) the coordinate vector is $`c_*X/\sqrt H`$ with $`c_*=\sqrt{e^{2H}-1}`$, and the rows are $`d_i=c_*(e^{iH},-\gamma e^{-iH})`$. At $i=0,\lfloor1/H\rfloor$ these rows divided by $\sqrt H$ form a uniformly invertible matrix. Thus $`c_*X/\sqrt H`$ differs in second norm by $O(\sqrt H)$ from the joint innovation sum there. In every unit direction the latter has coefficients with maximum $O(\sqrt H)$ and squared sum $\gamma^{-2}$. The normal replacement after (7) in the cited argument gives a centered normal limit of variance $1/2$ in each direction. This proves (6). In particular, for every $b\in O$ and $v=X(b)$,

~~~math
                         M_\nu(b)\ll(1+\|v\|^2)^{-1}.                 \tag{7}
~~~

In each pair at least one endpoint has coordinate norm at least $`\|v\|/2`$. Sum the mass of that endpoint and use $\nu\le2\mu$.

Consider either direction of time. The active coordinate $Y$ is $X_+$ in forward time and $X_-$ in reverse. In either direction the label $a$ gives the update $`T_aY=\beta Y+\sqrt H\,a`$. Write $p_a$ for the independent label probabilities and $Kf(Y)=\sum_a p_a f(T_aY)$. Use the [scalar transition test (5)–(7)](exponentially-long-translations-with-large-coefficients-for-a-salem-lift.md#controlling-the-boundary-of-the-graph) with the Gaussian-smoothed density $g_H$ of that proof,

~~~math
       G(z)=g_H(z)+e^{-\delta_*/H}e^{-\theta z^2},\qquad
       \bar q_a(z)=p_a G(T_a z)/KG(z)
~~~

for suitable fixed $`\delta_*,\theta>0`$. With $q$ the true conditional law on the clock and with $\epsilon=(h_0-H)_+$, we have for small fixed $\eta>0$ and some $b>0$

~~~math
 \begin{aligned}
  \mathbb E_\mu D_{\rm KL}(q\Vert\bar q)+
                  \mu\{|Y|>\eta/\sqrt H\}&\ll\epsilon+e^{-b/H},
  \\ KG(z)/G(z)&=\gamma(1+O(e^{-b/H}))
                                 &&(|z|\le 2\eta/\sqrt H),
  \\ G(z)\to g(z),\qquad (\ln G)'(z)&\to -4z
                                 &&\text{locally uniformly},
           \\ |(\ln G)'(z)|&\ll 1+|z| &&(|z|\le 2\eta/\sqrt H).
 \end{aligned}                                                       \tag{8}
~~~

Here the scalar test uses only stationarity, bounded states and the mean relative entropy cost $h_0$, all valid on the clock. Its telescoping identity gives the divergence bound. For the tail bound repeat the test with separate parameters chosen as in (8) there, so the last nonnegative loss in (7) there is bounded below by a positive constant on this tail. For the fixed test $G$ the central ratio follows by the exponentially small absolute error of the smoothed density and its lower bound on this range, taking $\eta$ small. For the derivatives use the [tilted Fourier estimates](exponentially-long-translations-with-large-coefficients-for-a-salem-lift.md#a-density-with-exponentially-small-absolute-error) with one extra absolute frequency factor in the inversion integral. The high frequency tail costs $`O(s_*^{-2}e^{-c_3/H})`$ where $`s_*=e^{-\alpha/H}`$ is the smoothing parameter with $2\alpha\lt c_3$. The low frequency bound after multiplying by absolute frequency is integrable uniformly. This gives convergence of the untilted derivatives to $g'$ and a uniform derivative bound for the tilted densities. Choose the tilt with mean $z$ as there. Its parameter is $`O(|z|)`$ and its density at its mean is bounded below. Undoing the tilt gives the last bound, also valid for the added Gaussian.

Write $`P,Q,Q_*`$ for histories from the joint law $\mu$ using independent labels, the true transitions and the auxiliary transitions $\bar q$, respectively. Include the starting state and all labels, continuing the auxiliary and independent paths anywhere on $O$. Put $R=e^{mH}$ and $`E_B=\{|Y_0|,|Y_m|\le B\}`$ for fixed $B$. We claim

~~~math
      \int_{E_B}\left|\frac{dQ}{dP}
                        -R\frac{g(Y_m)}{g(Y_0)}\right|dP=o_B(1).     \tag{9}
~~~

In fact the chain rule and (8) give $`D_{\rm KL}(Q\Vert Q_*)\ll m(\epsilon+e^{-b/H})=o(1)`$, so their total variation distance is $o(1)$. With $Q$-probability $1-o(1)$ the entire path has $`|Y_i|\le\eta/\sqrt H`$ by (8). On such paths in $E_B$ the density of $`Q_*`$ relative to $P$ is the proposed expression times $1+o_B(1)$ by telescoping (8), giving integrated error $o_B(1)$. For the other paths in $E_B$, use

~~~math
       Y_i=\gamma^{m-i}Y_m-\sqrt H\sum_{l=i}^{m-1}\gamma^{l-i+1}a_l.
~~~

Under $P$ the weighted sum including $\sqrt H$ has independent centered terms with sum of squared bounds $O(1)$. Thus by Hoeffding's inequality the $P$-mass of these paths is $O(m e^{-b'/H})$ for some absolute $b'>0$. This remains negligible after multiplication by $R$ for $c\lt b'$, proving (9).

Given a list $a$, put $[a]=\sum_{i<m}\beta^i a_i$ now indexing the labels by the exponents contributed instead of chronological order, and $p(a)=\prod_{i<m}p_{a_i}$. For a forward history let $z$ be its starting state at phase $s-m$ and $x=\beta^m z+[a]$ its endpoint at phase $s$. Set

~~~math
           \mathcal R(s,x)=\frac{\mu(s,x)}{g(X_+(x))g(X_-(x))}.
~~~

On the set $`\|X(z)\|,\|X(x)\|\le B`$ we obtain

~~~math
     \sum_{s,z,a}p(a)
           |\mathcal R(s-m,z)-\mathcal R(s,x)|=o_B(1/R),             \tag{10}
~~~

with the sum restricted to this set. Indeed the true history has equal masses in either direction. Apply (9) in both directions, subtract and divide by $R g(X_+(x))g(X_-(z))$, bounded below by a positive constant times $R$. The endpoint change of variables is bijective at each fixed list since $\beta$ is a unit. Zero masses cause no problem since (9) is an integrated estimate of absolute errors.

## A local limit in the expanding coordinate

Let $R=e^{mH}\to\infty$, with $R\le e^{c/H}$ for a sufficiently small absolute $c$. For the random displacement in (4) define

~~~math
          (R U,V)=X\left(\sum_{i\lt m}\xi_i\beta^i\right),\qquad
          \Lambda_H=R\,\mathcal L(RU,V).
~~~

Then $\Lambda_H$ tends on compactly supported continuous tests to the measure with density $g(0)g(z)$ at $(x,z)$. Also

~~~math
                   \sup_{a\in\mathbb R}
                   \Lambda_H([a,a+1]\times\mathbb R)\ll1.             \tag{11}
~~~

To see this, the characteristic function of $(U,V)$ is

~~~math
       \chi_H(u,v)=\prod_{i=0}^{m-1}
          \cos^2\left(\frac{\sqrt H}2
                        (u\gamma^{m-i}-v\gamma^{i+1})\right).
~~~

The variances of $U,V$ are both $H(1-R^{-2})/(2(e^{2H}-1))\to1/4$ and their covariance is $-mH\gamma^{m+1}/2\to0$. Their largest digit coefficient tends to zero. Thus $\chi_H(u,v)\to e^{-(u^2+v^2)/8}$ pointwise by Taylor expansion.

For each fixed $B$ and $`|v|\le B`$, we have

~~~math
 \begin{aligned}
    |\chi_H(u,v)|&\le e^{-c_2(u^2+v^2)}
                         &&(|u|\le H^{-1/2}),
    \\ |\chi_H(u,v)|&\le e^{-c_3'/H}
                         &&(H^{-1/2}\le |u|\le BR)
 \end{aligned}
~~~

with absolute positive constants for small enough $H$ depending on $B$. The first bound follows from $\cos^2 z\le e^{-z^2}$ for $`|z|\le1`$ and the covariance lower bound. For the second, $`\sqrt H\,|u|\gamma^{m-i}`$ runs from at most $B\sqrt H$ to at least $\gamma$. It spends at least a constant times $1/H$ steps between $1/4$ and $1/2$, while the other term has magnitude at most $B\sqrt H$. Each corresponding factor is bounded away from one.

For a Schwartz test $f$ with compactly supported Fourier transform and the convention $`\widehat f(u,v)=\int f(x,z)e^{-i(ux+vz)}\,dx\,dz`$, inversion gives

~~~math
        \int f\,d\Lambda_H=\frac1{(2\pi)^2}\int
                              \widehat f(u/R,v)\chi_H(u,v)\,du\,dv .
~~~

The first bound permits dominated convergence in the lower range and the second costs $O_f(R e^{-c_3'/H})=o(1)$ on taking $c\lt c_3'$. The limit is the integral against $g(0)g(z)$. The same inversion in one variable with $v=0$ gives (11) by majorizing the unit interval with a nonnegative Schwartz function of compact Fourier support and translating. Such a majorant is obtained by scaling the squared modulus of the inverse transform of a smooth compactly supported function with positive integral. Translations do not change the modulus of the Fourier transform.

For smooth compactly supported $f$ one may truncate its Fourier transform by a smooth cutoff, converging in Schwartz norms. The approximation error in these integrals is uniform by (11), summing its supremum on successive unit strips. Continuous compactly supported tests follow by uniform approximation on a common compact support.

## Two histories sharing one word at a rare displacement

At each position independently take three independent fair bits $B_i,C_i,D_i$. As in the [shared word construction](ordinary-binary-continuations-at-a-random-cut-in-the-original-word.md#sharing-one-binary-word), put

~~~math
           a_i^-=B_i-C_i,\quad a_i^+=D_i-C_i,\quad
           \xi_i=a_i^+-a_i^-=D_i-B_i,\qquad v=X([\xi]).
~~~

Here two conditional local bounds will preserve the factor $1/R$ in the matching probability. For each fixed $B\ge 1$,

~~~math
 \begin{aligned}
       \Pr(\|v\|\le B\mid a^\pm)&\ll_B 1/R,
       \\ \Pr(\|X(\beta^{-m}(x-[a^-]))\|\le 3\mid\xi)&\gg_B 1/R
                      &&(\|X(x)\|,\|v\|\le B).
 \end{aligned}                                                       \tag{12}
~~~

The first line conditions on either one of the two complete lists. Given that list, the centered conditional digits of $\xi$ are independent and each is a sum of one or two independent centered fair bits, allowing signs. The same holds for the centered digits of $a^-$ given $\xi$, with uncentered conditional means $-\xi_i/2$. These facts follow by checking whether the fixed difference at a site is zero, leaving a common bit free, or nonzero, fixing both bits.

For either conditional array the modulus of the characteristic function above is now a product of absolute cosines to powers one or two. Its two frequency bounds still hold with constants halved, reducing $c$ if needed, also after exchanging the two variables by reversing the indices. The uniform strip upper bound proves the first line of (12).

For the second line put $(R U_-,V_-)=X([a^-])$. The scaled starting point in that line is

~~~math
                (X_+(x)/R-U_-,\, R(X_-(x)-V_-)).
~~~

The conditional means of $(U_-,V_-)$ are $(-v_1/(2R),-v_2/2)$, each bounded by $B/2$. The two variances have all limit points in $[1/8,1/4]$, and the covariance is $O(mH/R)=o(1)$ by summing the products of the coefficients. Pass along any subsequence to limits of the means, variances and target $X_-(x)$. The centered characteristic functions converge to those of independent normals with these limiting variances by the same Taylor expansion. Apply the local limit argument with the two coordinates exchanged and with $X_-(x)$ subtracted in the second coordinate before rescaling. The centering and translation introduce only unit complex phases at the unscaled frequencies. The measures

~~~math
                 R\,\mathcal L(U_-,R(V_--X_-(x))\mid\xi)
~~~

converge on compact tests to the first limiting normal law with its limiting mean, times Lebesgue measure times the second normal density at the limiting target. A nonzero nonnegative smooth test supported inside the unit square $(-1,1)^2$ has strictly positive limit. On its support the scaled starting point has norm at most three for large $R$. Subsequence selection proves the uniform lower bound.

Now in (10) take two histories from the same $z$ to $x=\beta^m z+[a^-]$ and $x'=x+[\xi]$. Restrict to

~~~math
          \|X(z)\|\le 3,\quad \|X(x)\|,\|v\|\le B.
~~~

Each of the two errors in (10), summed over $s,z$ and averaged over the three binary lists on this event, is $o_B(R^{-2})$. Indeed both endpoints of each history lie in a fixed compact set in scaled coordinates. Given its own list, the condition on $v$ costs another $O_B(1/R)$ by (12). Thus by the triangle inequality the same bound holds for the averaged absolute difference between $\mathcal R(s,x')$ and $\mathcal R(s,x)$.

Change variables from $z$ to $x$ at fixed lists. Conditional on $\xi$ the difference now depends only on $s,x$, and the remaining restriction on $z$ costs at most a factor $O_B(R)$ to remove by the second line of (12). Multiplying by the bounded density factors at $x'$ gives

~~~math
   R\mathbb E_\xi {\bf1}_{\|v\|\le B}
       \sum_{s,x:\,\|X(x)\|\le B}
      \left|\mu(s,x+[\xi])-
            \mu(s,x)e^{-2(\|X(x)+v\|^2-\|X(x)\|^2)}\right|=o_B(1).
                                                                        \tag{13}
~~~

Take the minimum of each compared quantity with $\mu(s,x)$. For $`\|v\|\le K`$ fixed, the restriction on $X(x)$ may then be removed by sending $B\ge K$ to infinity, since both minima are bounded by $\mu(s,x)$, (6) gives tightness and (11) bounds the scaled mass of this displacement range. The replacement of $\mu$ by $\nu$ in the true match costs $O_K(H)$ in the scaled integral by (5) and (11). The predicted match, upon summing against $\mu$, converges uniformly on compact sets of $v$ by (6) and subsequence selection to the integral of the minimum of a normal density and its translate. The two densities cross on the bisecting hyperplane, giving $`2\Phi(-\|v\|)`$ for variance $1/4$.

Finally outside a ball of radius $K\ge2$, (7) and (11) bound the scaled integral of the true match by $O(1/K)$. Indeed for first coordinate of modulus at most $K$ there are $O(K)$ unit strips and the bound is $O(K^{-2})$ on each. Beyond these strips sum the inverse squares. Using continuous cutoffs in the local limit proves $R J(m)\to\kappa$.

## The maximum inside each cut

Put $\delta=\sqrt H R$, $w_i=\sqrt H e^{iH}$. If $\delta\to\infty$, the last displacement alone gives $D(m)\to1$ by (7). Otherwise pass to subsequences with $\delta$ bounded, so $mH=O(T)$. We compare the true and auxiliary histories simultaneously for all $i\lt m$ ending at a given phase $s$. Write $\mu_s$ for the conditional law at phase $s$ and use total variation distance $d_{\rm TV}$.

We first bound the initial unit displacement,

~~~math
       \mathbb E_s\max_{0\le i\lt m}d_{\rm TV}
          (\mu_{s-i},\mu_{s-i}(\cdot+1))
                    \ll\sqrt H(1+mH)+\sqrt m H=o(\delta).           \tag{14}
~~~

For a phase $j$, let $u$ be the conditional label mean and $q_0$ the zero probability in the direction in use. In each direction the [bias and occupancy estimates (2)](ordinary-binary-continuations-at-a-random-cut-in-the-original-word.md#a-stationary-process-from-finite-words) apply with error $O(H^2)$ here. Thus

~~~math
      \mathbb E_{\mu_j}(|u|+|q_0-1/2|)
            \ll \sqrt H\,\mathbb E_{\mu_j}|Y| + r_j,\qquad
          \mathbb E_j r_j^2\ll H^2,
~~~

taking $r_j$ to bound both directional errors by conditional Cauchy–Schwarz. For the transition from phase $j-1$ to $j$, each deterministic map $x\mapsto\beta x+a$ for $a=0,1$ pushes $\mu_{j-1}$ within total variation

~~~math
       O\left(\sqrt H\big(\mathbb E_{\mu_{j-1}}|X_+|
                  +\mathbb E_{\mu_j}|X_-|\big)+ r_{j-1}+r_j\right)
~~~

of $\mu_j$. Indeed the forward and reverse masses of this edge are equal. Replace both label probabilities by $p_a$ and divide by $p_a\ge1/4$, using the preceding estimate. The two pushed laws are unit translates, so the same bound holds for the distance between $\mu_j$ and its unit translate by the triangle inequality.

In either orientation conditional Jensen gives $`\mathbb E_{\rm next}|Y|\ge\beta\mathbb E_{\rm current}|Y|-\sqrt H\,\mathbb E_{\rm current}|u|`$. Iterating toward the last phase in that orientation bounds the maximum of the conditional absolute means over a window by the terminal mean plus $\sqrt H$ times the sum of conditional mean absolute biases. Averaging the bound over windows of length $m+1$ gives $O(1+mH)$ by (6) and $\mathbb E_\mu u^2\ll H$. The averaged maximum of $r_j$ is $O(\sqrt m H)$ by summing squares. This proves (14), since $mH\to\infty$.

Let $P_i(a\mid z)$ now denote the auxiliary probability of a length $i$ list starting at $z$. Define the loss on this history by

~~~math
         A_i(z,a)=\left(1-\frac{P_i(a\mid z+1)}{P_i(a\mid z)}\right)_+.
~~~

The auxiliary endpoint law from $\mu_{s-i}$ is within total variation $b_{s,i}$ of the true endpoint $\mu_s$, where $b_{s,i}$ is the total variation distance of the two entire history laws. By (8), the chain rule and Pinsker,

~~~math
            \mathbb E_s\max_{i\lt m} b_{s,i}\ll\sqrt m H=o(\delta).
~~~

Indeed for each phase the squared distances are bounded by the same sum of conditional divergences over the preceding $m$ phases.

On histories the change $z\mapsto z+1$ with labels fixed shifts the endpoint by $\beta^i$. Comparing the auxiliary history law to its translate therefore bounds the endpoint distance by the initial unit distance plus the auxiliary expectation of $A_i$, by the triangle inequality separating the initial mass and the conditional probabilities. Replace that expectation by its true one at cost at most $b_{s,i}$. With two more such errors for the endpoints and with (5), (14), we obtain

~~~math
              D(m)\le \mathbb E_Q\max_{i\lt m} A_i +o(\delta),         \tag{15}
~~~

where each $A_i$ is read on the last $i$ steps of a single stationary history of length $m$.

Write $Y_{-i},Y_0$ for the forward active coordinates at the start and end of that last segment. Outside an event of probability $O(mH^2)=o(\delta)$ all coordinates of the path have modulus at most $\eta/\sqrt H$ by (8). The translated path then stays within $2\eta/\sqrt H$ since $\delta$ is bounded. Telescoping (8) gives

~~~math
      \ln\frac{P_i(a\mid z+1)}{P_i(a\mid z)}
        =\ln\frac{G(Y_0+w_i)}{G(Y_0)}
          -\ln\frac{G(Y_{-i}+\sqrt H)}{G(Y_{-i})}+O(m e^{-b/H}).
~~~

The initial term costs $o(\delta)$ in the expectation of the maximum loss. Indeed the map $`u\mapsto (1-e^u)_+`$ is one-Lipschitz. The derivative bound gives an error $`O(\sqrt H(1+\max_{i<m}|Y_{-i}|))`$. Its expectation is $O(\sqrt H(1+mH))$ by splitting into blocks of length at most $1/H$. On each block the expected maximum is bounded. To see this, multiply the recursion by $\gamma^l$ at step $l$ from the block start. The initial value has bounded first moment, the expected absolute sum of weighted bias terms is $`O(\sqrt H\,H^{-1}\mathbb E_\mu|u|)=O(1)`$, and the centered terms form a martingale with bounded second moment and hence bounded expected maximum. The inverse weights are bounded by $e$.

If $\delta\to d_0>0$, on compact sets of $Y_0$ the remaining losses converge uniformly in $i$ to the expressions

~~~math
             (1-\exp(-4w_i Y_0-2w_i^2))_+.
~~~

These are nondecreasing in $w_i\ge0$ since the exponent is decreasing wherever it is negative. Thus (6) and $w_{m-1}=\gamma\delta$ give an upper limit $2\Phi(d_0)-1$ in (15). If $\delta\to0$, divide by $\delta$. On compact sets the losses are now $`4(w_i/\delta)(Y_0)_++o(1)`$ by (8). They are bounded on the good event by $`O(1+|Y_0|)`$ after division, uniformly integrable by (6). The upper limit for $D(m)/\delta$ is therefore $4\mathbb E(Z_1)_+=a_0$ for $Z_1$ normal of variance $1/4$.

For the reverse bound use the last power alone, testing the change of $X_+$ under $\nu$ by a function between zero and one. Its translated value is $X_++\gamma\delta$. For $\delta\to d_0>0$ the half-line above $d_0/2$ gives the lower limit $2\Phi(d_0)-1$ by (5)–(6). For $\delta\to0$ take a fixed smooth increasing step $f$ with derivative of compact support. The difference quotient divided by $\delta$ converges uniformly to $f'$. Thus the lower limit of $D(m)/\delta$ is at least $`\int f'(z)g(z)\,dz`$. Concentrating the derivative at zero gives $a_0$, proving (1).

## The sharp balance

At $mH=T/4+t$ for bounded $t$ we have

~~~math
         J(m)+D(m)=H^{1/4}
                      \big(\kappa e^{-t}+a_0 e^t+o(1)\big).
~~~

Taking $m$ nearest to $(T/4+\tfrac12\ln(\kappa/a_0))/H$ gives the upper bound in (2). For the converse, $J$ is nonincreasing on the whole half-line. Write each minimum as the integral of the product of two superlevel indicators over the common level. For each cut and level the averaged autocorrelation is nonincreasing by the [Fourier product (1)](an-abel-variance-bounded-below-for-ordinary-subset-sums.md#the-list-in-the-finite-group) applied to the indicator. Also $D$ is nondecreasing by definition. At $\lfloor T/(8H)\rfloor$ we have $J\sim\kappa H^{1/8}$, and at $\lfloor T/(3H)\rfloor$ we have $D\sim a_0 H^{1/6}$. Hence all competing lengths with sum $O(H^{1/4})$ lie between these two indices. In this range (1) applies and $\delta\to0$. The two positive asymptotics in (1) imply $t=mH-T/4$ stays bounded for such competitors. Minimizing the displayed strictly convex function proves (2) and (3).

This establishes the lower bound with its leading term on the calibrated Salem sequences. It leaves open the proposed stronger universal estimate for all multipliers and the existence of any Salem sequence with $H\to0$.
