# Tight sets at fractional collision orders

The two couplings in the [proof for orders above one](a-common-space-of-dimension-below-the-log-count-for-tight-masks.md#paying-for-the-remaining-sites) coincide at order one and reverse order below it. Here we count nonzero differences outside the predicted set. Deleting those sites leaves a sample inside the set at an intensity strictly above its ordinary collision threshold. This gives a test for tightness using only one sampling intensity.

## Statement

Use any of the three settings of the [fractional moment theorem](fractional-collision-moments-from-a-short-description-of-site-weights.md#statement). Write $M$ for the log number of ordinary sums on $n$ sites, $h=M/n$ and $H\sim h$ for the log measure of the lift. For a uniform prime-cycle character let $c_i$ be its real part on the power at site $i$. Put

~~~math
     W_B(t)=-\ln\mathbb E\exp\left(-t\sum_{i\in B}(1-c_i)\right).
~~~

A family of sets is [tight](a-common-space-of-dimension-below-the-log-count-for-tight-masks.md) if $W_B((1+\delta)H)\le H|B|+o(M)$ uniformly on it for some fixed $\delta>0$. We have $W_B(H)\ge H|B|-o(M)$ uniformly over all sets.

Let the bits have fixed bias $\tau\in(0,1)$ and put $a=\tau^2+(1-\tau)^2$, $q=1-a$, $\ell=\ln(1/a)$. Write $C(J)=\mathbb E\prod_{i\in J}(a+q c_i)$ for the collision probability, $D(J)=-\ln C(J)$, and $\mu_J$ for the character law normalized from this product. Put

~~~math
        m_i(J)=\mathbb E_{\mu_J} c_i,\qquad
        A(J)=\{i:m_i(J)\ge1/2\}.
~~~

Fix $0<r\le1$, take $k/M\to\lambda\in(0,\infty)$, and weight the uniform $k$-subset by $C(J)^r$. Set

~~~math
      A=a^r,\qquad d=1-A,\qquad
      u=\min(1,\max(0,\lambda/r-A/d)),\qquad
      L=A+du,\qquad y=u/L.
~~~

**Theorem.** With probability tending to one, $A(J)$ belongs to a deterministic tight family and $|A(J)|=un+o(n)$. If $0<u<1$, there is a deterministic family of $\exp(o(M))$ sets of sizes $un+o(n)$ and a choice $V$ from this family, using only a deterministic number $o(k)$ of initial sites in a random ordering of $J$, such that in probability

~~~math
       |A(J)\mathbin{\triangle} V|=o(n),\qquad
                           |J\cap V|/k\longrightarrow y .             \tag{1}
~~~

Thus the [common Fourier space and the shift estimates](a-common-space-of-dimension-below-the-log-count-for-tight-masks.md#individual-shifts) apply to the active regions at these orders as well.

## A test on an arbitrary set of sites

For deterministic $B$, let $R_s(B)$ be the mean of $D(K)$ on a random subset $K\subseteq B$ formed by independent retention with probability $s h$, for fixed $s>0$. Uniformly in $B$,

~~~math
             R_s(B)\ge\min(s\ell,1)H|B|-o(M).                        \tag{2}
~~~

Indeed apply the [short list inequality (3)](fractional-collision-moments-from-a-short-description-of-site-weights.md#an-inequality-under-biased-sampling) to this law. Its insertion odds are at most $2s h$ eventually, including zero on the forbidden sites. For each fixed tolerance, the list of possible $F\in[0,1]^n$ has expected size $\exp(o(M))$ and is generated independently of $K$. For each member,

~~~math
       \ell\sum_{i\in K}(1-F_i)+H\sum_i F_i
            \ge s h\ell\sum_{i\in B}(1-F_i)+H\sum_{i\in B}F_i-o(M)
~~~

simultaneously in the sense that the expected largest positive shortfall is $o(M)$. For each fixed positive fraction of $M$, the lower tail for a fixed member is exponentially small in $M$ by the bounded independent summand estimate with variance $O(M)$. Apply a union bound given the list and then average. The shortfall is at most $s h\ell n=O(M)$. Minimize the right side and send the list tolerance to zero. Since the argument applies to any sequence of sets, including a worst one, this proves (2).

Fix $s_0>1/\ell$. We claim the following equivalence, uniform over a family of sets.

~~~math
   \boxed{\displaystyle B\ \text{is tight}
            \quad\Longleftrightarrow\quad R_{s_0}(B)\le H|B|+o(M).}    \tag{3}
~~~

In fact, for every fixed $s_1$ strictly between $1/\ell$ and $s_0$ and any fixed $b>1$,

~~~math
       W_B(bH)\le R_{s_0}(B)+O_{b,s_0,s_1,q}(R_{s_0}(B)-R_{s_1}(B))
                                  +o(M).                             \tag{4}
~~~

To prove this, differentiate the independent sampling law in $s$. The derivative is the sum of the mean one-site increments times $h$. At an unused site the increment is $-\ln(a+q m_i(K))\ge q(1-m_i(K))$. The expected number of used sites is $O(M)$. Consequently

~~~math
       h\sum_{i\in B}\mathbb E[1-m_i(K)]
                       \le q^{-1}\frac{d}{ds}R_s(B)+O(hM).
~~~

Here $m_i(K)\in[0,1]$ by Fourier positivity. Relative entropy of $\mu_K$ against uniform is at most $D(K)$. Comparison with the exponential tilt on $B$ gives $W_B(bH)\le D(K)+bH\sum_{i\in B}(1-m_i(K))$. Average this bound over $K$ and over $s\in[s_1,s_0]$, using monotonicity of $R_s$, to obtain (4). In particular (2) proves the reverse implication in (3). The argument also applies in expectation over any random choice of $B$, by averaging (2) and (4).

Conversely let $B$ be tight and use the character law tilted at $t=(1+\delta)H$ witnessing tightness. Its relative entropy is at most $W_B(t)$, and its expected sum of $1-c_i$ on $B$ is $W_B'(t)=o(n)$ by concavity and the lower bound at $H$. For $a>1/2$ we have $-\ln(a+q c_i)\ll_a (1-c_i)$. The same trial law for $D(K)$ therefore gives $R_s(B)\le H|B|+o(M)$ for every fixed $s>0$. For $a=1/2$ first use a fixed $a'>1/2$. Each outcome of one signed difference has probability under $a=1/2$ at least $1/(2a')$ times its probability under $a'$. Thus the additional mean cost is at most $sh|B|\ln(2a')$. Let $a'\downarrow1/2$. This proves (3). Combining with the deterministic $D(K)\le\ell |K|$ shows that every tight family attains (2) up to $o(M)$ at every fixed intensity.

## Predicting the active set

The [adjacent fractional moments and insertion theorem](adjacent-fractional-moments-by-deleting-a-site.md#statement) gives concentration of the $m_i(J)$ at zero and one in proportions $1-u,u$, ignoring the $o(n)$ sampled sites. It also gives

~~~math
                 D(J)/M\longrightarrow u+\lambda(1-y)\ell
~~~

in probability and mean. If $u=0$ or $u=1$, the claim of tightness follows by comparison to the empty or full interval, since changing $o(n)$ sites changes $W_B(bH)$ by $o(M)$ for fixed $b$. For the full interval use $\exp(-bH(1-c_i))\ge(1+c_i)/2$ eventually and the full support bound. Assume $0<u<1$ from now on.

Use the [short-prefix argument](a-common-space-of-dimension-below-the-log-count-for-tight-masks.md#predicting-the-active-region-from-a-short-prefix) for the uniformly ordered list $I_1,\ldots,I_k$ with tilted law $\mathbb P$. We record its consequences and why they apply. The relative entropy per site against independent uniform sampling tends to $\kappa=-\ln L+(1-y)\ln A$. For each slot given all the others, write $J'$ for the set of these others. The conditional probabilities are proportional to $(a+q m_i(J'))^r$ on unused sites, and each is at most $1/(A(n-k))$. The marginal law of $J'$ has bounded density relative to the tilt at size $k-1$. Thus $m_i(J')$ have the same endpoint limits. Also

~~~math
                   \mathbb E|A(J')\mathbin{\triangle}A(J)|=o(n),
~~~

since restoring one site multiplies $1-m_i$ by at most $1/a$ and the two active sets have the same limiting size fraction. It follows that the full conditional probability vector differs by $o(1)$ in mean $\ell^1$ norm from the vector with values $1/(nL)$ on $A(J)$ and $A/(nL)$ elsewhere. Its mean relative entropy to uniform tends to $\kappa$ as well, by boundedness of the relative densities.

The total difference between conditioning on all other sites and just on predecessors, measured by mean conditional relative entropy, is therefore $o(k)$. As in the linked argument, at some deterministic $p+1$ with $p=o(k)$ the difference tends to zero. By Pinsker's inequality, the next-site probabilities $p_i$ given the first $p$ sites approximate the same vector. For

~~~math
                  B=\{i:np_i>(1+A)/(2L)\},
~~~

we obtain $\mathbb E|B\mathbin{\triangle}A(J)|=o(n)$, $|B|/n\to u$ and $\sum_{i\in B}p_i\to y$ in mean. Conditional exchangeability gives $\mathbb E|J\cap B|=ky+o(k)$.

Let $\pi_B$ give weights one to $B$ and $A$ to the other sites, normalized to total mass one. Given the prefix, write $\mathbb P_{\rm tail}$ for the true law of the remaining $N=k-p$ slots. With $\mathrm{KL}$ denoting relative entropy,

~~~math
          \mathbb E\,\mathrm{KL}(\mathbb P_{\rm tail}
                            \Vert\pi_B^{\otimes N})=o(M).              \tag{5}
~~~

Indeed the mean conditional relative entropy to independent uniform sampling is at most $k\kappa+o(k)$ by the chain rule. The expected log density of $\pi_B^{\otimes N}$ relative to that uniform law, evaluated on the true tail, is

~~~math
        \mathbb E\left[(N-\#\{\text{tail slots in }B\})\ln A
                         -N\ln(A+d|B|/n)\right]=k\kappa+o(k).
~~~

Subtract to obtain (5).

## The nonzero differences outside the prediction

Condition the signed differences on a return at $J$. Given the ordered list, let $N_{\rm out}$ count the nonzero differences on $J\setminus B$. We claim

~~~math
                            \mathbb E N_{\rm out}=o(M).              \tag{6}
~~~

The first $p$ slots cost $o(M)$ even without this conditioning. For each subsequent slot the prefix, and hence $B$, is known given all the other slots. At a proposed unused position $i$ its conditional nonzero probability under a return is

~~~math
           1-\frac{a C(J')}{C(J'\cup\{i\})}
                    =\frac{q m_i(J')}{a+q m_i(J')}.
~~~

The sum of $m_i(J')$ off $B$ is $o(n)$ in mean by endpoint concentration and $\mathbb E|B\mathbin{\triangle} A(J')|=o(n)$. Apply the upper bound $1/(A(n-k))$ on the slot probabilities. The resulting $o(1)$ estimate is the same for every tail slot by conditional exchangeability, proving (6).

Choose $\epsilon_M\to0$ slowly. With probability tending to one over the ordered list, at least half the conditional return probability comes from words with $N_{\rm out}\le\epsilon_M k$, by (6) and Markov. The signed sum on $J\cap B$ has its largest atom at zero by nonnegativity of its Fourier product. Hence for such lists, with $l=|J\setminus B|$,

~~~math
    C(J)\le 2 C(J\cap B)\,a^l
              \sum_{j\le\epsilon_M k}\binom lj(q/a)^j
                     \le C(J\cap B)\,a^l\exp(o(M)).
~~~

The reverse bound without the error follows by requiring all outside digits to vanish. Since every log cost is bounded by $k\ell$ and $\mathbb E l=k(1-y)+o(M)$, this proves

~~~math
                    \mathbb E D(J\cap B)=uM+o(M).                    \tag{7}
~~~

## The intensity inside the predicted set

Keep the actual prefix law and replace its conditional tail by the product in (5). Compute the cost on the set of distinct tail sites inside $B$. This loses at most $p\ell=o(M)$ from (7) on the original law. The change of tail law costs another $o(M)$ in expectation. Indeed replacing one slot changes the log cost by at most $\ell$, since both sets extend the common remaining set by at most one site. For this cost $F$, the independent reference conditional on the prefix satisfies

~~~math
           \ln\mathbb E_{\rm ref}\exp(t(F-\mathbb E_{\rm ref}F))
                                  \le Nt^2\ell^2/8
~~~

for real $t$ by the bounded differences estimate. Apply the relative entropy inequality to both signs and average over the prefix. By (5) the difference of the two means is bounded by $o(M)/t+Nt\ell^2/8$ for each fixed $t>0$. Let $t$ decrease to zero after taking the input limit.

Under the product reference, conditional on the number of distinct tail sites in $B$, their set is uniform in $B$ by symmetry. The expected number of repeats is $O(k^2/n)=o(M)$ since the maximum site probability is at most $1/(An)$. The number of hits in $B$ before removing repeats is binomial of conditional mean

~~~math
                 \frac{N |B|}{n(A+d|B|/n)}
                             =s_0 h |B|+o(M)\quad\text{in mean},
                    \qquad s_0=\lambda/L=r/d .
~~~

Its conditional standard deviation is $O(\sqrt k)$. Couple the resulting uniform subset to a Bernoulli subset of $B$ with probability $s_0 h$ by using a common random ordering and the two random sizes. Their expected size difference in absolute value is $o(M)$, hence so is the difference in mean cost. We conclude

~~~math
              \mathbb E R_{s_0}(B)=uM+o(M)
                              =H\mathbb E|B|+o(M).
~~~

Crucially $s_0>1/\ell$ since $d=1-e^{-r\ell}<r\ell$. Equations (2) and (4) now imply $\mathbb E W_B(2H)\le H\mathbb E|B|+o(M)$. The deterministic lower bound $W_B(2H)\ge H|B|-o(M)$ and Markov's inequality give tightness with probability tending to one by choosing a deterministic tolerance tending to zero sufficiently slowly. Since $\mathbb E|A(J)\mathbin{\triangle}B|=o(n)$, the same holds for $A(J)$.

Finally cover the typical tight family of predicted sets by [Hamming balls](a-common-space-of-dimension-below-the-log-count-for-tight-masks.md#counting-the-fourier-modes) of radius $o(n)$ and take one representative in each occupied ball. Restrict throughout to typical sets with size $un+o(n)$. Let $V$ be a nearest representative to $B$ with a fixed tie rule. This uses only the prefix and $\mathbb E|B\mathbin{\triangle}V|=o(n)$. Under the product reference in (5) the count in $V$ is binomial with parameter $\pi_B(V)$ tending to $y$ in mean. For every fixed tolerance, deviations of its frequency from its conditional parameter have exponentially small probability on scale $M$, uniformly in the prefix. The binary relative entropy bound and (5) transfer this to probability $o(1)$ under the true law. The prefix has size $o(k)$, proving (1).

## Moments inside any deterministic tight set

There is a further consequence of (3). Let $B$ be any deterministic tight set of size $m\asymp n$ and put $M_B=Hm$. For a uniform $k$-subset $K$ of $B$ with $k/M_B\to\lambda>0$, for each fixed $r>0$ reset $A=a^r$ and $d=1-A$. Then

~~~math
    \boxed{\displaystyle
     -\frac1{M_B}\ln\mathbb E C(K)^r
             \longrightarrow\min_{0\le v\le1}\{rv-\lambda\ln(A+dv)\}.} \tag{8}
~~~

For the lower bound on this rate, use the [short list and generating function proof](fractional-collision-moments-from-a-short-description-of-site-weights.md#from-the-generating-function-to-its-coefficients) restricted to $B$. Indeed weight independent retention of probability $sH$ on $B$ by $C^r$. The insertion odds still have a fixed multiple of $H$ as an upper bound. In the cost on each list member retain only the contribution $H\sum_{i\in B}F_i$ from the full sum. The exponential bound for that member is then $\exp(-M_B\min(r,sd))$. List and approximation errors are negligible on the scale $M_B$ as $M_B\asymp M$. Keeping one size and optimizing over $s$ gives the claimed lower bound.

For the reverse fix $0<v<1$ and let $B_v$ be the first $\lfloor vm\rfloor$ sites of $B$ in the original order. It is tight by [submodularity](counting-and-covering-masks-with-small-subset-sums.md#a-submodular-cost), since it is the intersection of $B$ with an interval. Indeed both have cost equal to $H$ times size up to $o(M)$ at the same fixed coupling above $H$, and both the intersection and union have the corresponding lower bound. By (3) and its proof, a uniform subset of $B_v$ of any size at most $k$ has mean log cost at most $H|B_v|+o(M)$. To see uniformity choose one fixed intensity $s$ with $sh|B_v|>2k$ eventually, use a random ordering and the binomial size, and apply monotonicity and the one-site cost bound.

Conditional on $|K\cap B_v|$, force all differences outside $B_v$ to vanish. The mean cost bound inside $B_v$ and Jensen's inequality give

~~~math
           \mathbb E C(K)^r\ge
            \exp(-rv M_B-o(M_B))\,\mathbb E A^{|K\setminus B_v|}.
~~~

The final expectation is $\exp(k\ln(A+dv)+o(M_B))$ by the falling factorial formula since $k=o(m)$ and $v$ is fixed in the interior. Optimize and approach the endpoints by continuity. This proves (8). In particular the [adjacent moment theorem](adjacent-fractional-moments-by-deleting-a-site.md#statement) applies again inside these sets for orders through one.
