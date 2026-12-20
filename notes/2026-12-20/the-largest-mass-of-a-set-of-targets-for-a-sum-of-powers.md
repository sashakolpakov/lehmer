# The largest mass of a set of targets for a sum of powers

How many lists of positions can have their sum of powers in a small set? We give the sharp exponential rate in the sparse range. It applies at every prime with a local arithmetic cutoff. A consequence is an inverse theorem with an explicit constant. The number of targets may be exponential in the length of the list.

## The bound at every prime

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$ and $x$ of order at least $n$ modulo $p$. Take any $m$ of the first $n$ powers starting at one. Label these $g_i$ for $i$ in an index set $I$ of size $m$. One may change the sign at any sites before sampling. Use the cutoff

~~~math
 \gamma=\min\big(\{1/100\}\cup
       \{\ln M(\beta):\beta\text{ a nontorsion algebraic unit},
          \ \deg\beta\le n/20,\ P_\beta(x)=0\bmod p\}\big)
~~~

with $P_\beta$ the minimal polynomial and $M(\beta)$ its Mahler measure. Choose $0<\sigma\le\gamma$. We will also treat the powers of a nontorsion algebraic unit with $H=\ln M(\beta)\to0$ and $0<\sigma\le H$, either in characteristic zero or after reduction preserving the partition of binary words by their sums.

Take a uniformly random ordered list $W$ of $j$ sites with replacement. The same result holds for sampling without replacement. Write $S(W)$ for the sum of its labels. Put

~~~math
 K_j(N)=\max_{|D|\le N}\Pr(S(W)\in D),\qquad M=m\sigma .
~~~

For $N\ge1$ assume

~~~math
 \sigma\to0,\qquad M\to\infty,\qquad j/M\to\lambda\in(0,\infty),
          \qquad (\ln N)/M\to\tau\in[0,1].
~~~

**Theorem.** With $`z_*=\min(1,\max(\tau,\lambda))`$ we have

~~~math
 \boxed{\displaystyle
 \limsup\frac{\ln K_j(N)}M\le F(\lambda,\tau)
   =\max_{0\lt z\le1}\{\lambda\ln z-(z-\tau)_+\}
   =\lambda\ln z_*-(z_*-\tau)_+.}                                   \tag{1}
~~~

On an interval of $m$ consecutive powers in the unit setting with $\sigma=H$ and degree $d$ satisfying $d\ln(6m)=o(M)$, the limit exists and equals the right side. In particular, for $0<\lambda<\tau<1$ the optimum is $\tau^{j+o(j)}$.

More generally, let $W$ have **any law** on $I^j$. In natural units of entropy,

~~~math
 \limsup\frac{\mathsf H(S(W))}M\le\tau
 \quad\Longrightarrow\quad
 \limsup\frac{\mathsf H(W)-j\ln m}M\le F(\lambda,\tau).               \tag{2}
~~~

It suffices to consider exchangeable laws in (2), since uniformly permuting the slots preserves the sum and can only increase input entropy. To deduce (1), condition the original list on success. Its entropy is the log number of lists before conditioning plus the log probability of success. Even without replacement that first term is $j\ln m+O(j^2/m)=j\ln m+o(M)$.

## How much information a short block carries

Work along a subsequence on which $j\ln m-\mathsf H(W)=O(M)$, since larger normalized deficits cannot violate (2). Write $h_b=\mathsf H(W_{b+1}\mid W_1,\ldots,W_b)$. By exchangeability and conditioning this is nonincreasing, with $\ln m-h_b=O(1)$ through $j/2$.

Fix a small $\kappa>0$. We can take a prefix $A$ of length $b$, a following block $V$ of length $l$ and the rest $C$ so that

~~~math
 b/l\le\kappa,\qquad b+l\le j/2,\qquad
 h_b-h_{b+l}\le\kappa,\qquad \theta=l/M\gg_\kappa 1 .
~~~

Indeed start at $\lfloor j/2\rfloor$ and repeatedly divide by $\lceil 2+1/\kappa\rceil$, rounding down. Among a sufficiently large fixed number of adjacent intervals at least one has the required drop. Constants here may depend on the sequence and $\lambda$.

Let $P_A$ be the one-letter law in the suffix given the prefix. For fixed $0<a<1$ set

~~~math
 T_A=\{i:P_A(i)\ge a/m\},\qquad z_A=|T_A|/m,\qquad z=\mathbb E z_A.
~~~

We claim for each $\epsilon>0$, with $\kappa$ sufficiently small, that

~~~math
                 \mathsf H(S(V)\mid A)\ge (z-\epsilon)M.             \tag{3}
~~~

We can pass to a further subsequence of any given subsequence. First observe

~~~math
 \mathsf H(S(V)\mid A)\le I(V;C\mid A)+\mathsf H(S(W))
                 \le j\ln m-\mathsf H(W)+\mathsf H(S(W))=O(M).
~~~

The first inequality follows by revealing $C$ and translating. The second uses the entropy chain rule. This gives the upper estimate needed for the independent probes even when the alphabet of possible sums is much larger.

Here are the details of the comparison. The [entropy bound for available signs (3)](a-sharp-upper-bound-for-layer-energy-on-every-set-of-powers.md#entropy-of-the-available-signs) with auxiliary size $K=4\lceil M/4\rceil$ and accuracy $\eta$ gives a fixed $L>0$ on an extracted sequence. For every sufficiently small fixed $\delta>0$ put

~~~math
                   v=e^{-L/\delta},\qquad q=\delta K/(vm).
~~~

Offer each site of $T_A$ independently with probability $q$ and add each offered label independently with probability $v$. Denote the offer flags by $G$ and the new sum by $Y$. Conditional on $A$ use fresh randomness. The estimate is uniform in the set and in the signs, hence

~~~math
                   \mathsf H(Y\mid A,G)\ge(1-\eta)z M-o(M).
~~~

For the reverse comparison, keep a binomial $(l,1/2)$ number of initial letters of $V$ and call their sum $X$. The conditional divergence of the block from $P_A^{\otimes l}$ averaged over $A$ is at most $\kappa l$ by the chain rule. One slot has information at most $\kappa$ about all other slots given $A$. Thus the [dummy slot calculation (4)–(9)](transferring-independent-probes-to-two-coloured-signings.md#leaving-a-slot-available) applies with alphabet $I$ and threshold $a/m$. In detail, with $\mu$ the law of $X$ given $A$ and $\Delta_v(\mu,g)$ the entropy increase on adding $g$ with probability $v$, it gives

~~~math
 \begin{aligned}
  \mathsf H(X\mid A)&\le\mathsf H(S(V)\mid A)+\kappa l+\ln(l+1),
  \\ \mathbb E\sum_{i\in T_A}\Delta_v(\mu,g_i)
     &\ll\frac{mv}{a}\left(\frac1\theta+
             \ln(1/v)(\sqrt\kappa+O(l^{-1/2}))\right).
 \end{aligned}
~~~

In the second estimate the information of a slot about $X$ is bounded by $(\mathsf H(X\mid A)+\kappa l)/l=O(1/\theta)$ using the preceding upper bound. The constants can be taken independent of $\kappa$.

Adding the probes to $X$ gives at least the entropy of the probes given $A,G$. The entropy gains are at most their individual gains at $\mu$ by data processing with independent noise. Thus their total expected gain is bounded by $q$ times the last sum. We obtain

~~~math
 (1-\eta)z\le\frac{\mathsf H(S(V)\mid A)}M
     +\kappa\theta+O\left(\frac{\delta/\theta+L\sqrt\kappa}{a}\right)+o(1).
~~~

Choose $\eta$ first, then obtain $L$, choose $\kappa$ small and finally choose $\delta$ small with the lower bound on $\theta$ fixed. This proves (3).

## Paying for the set of targets

The quantity to subtract for a block whose sum carries more information than the final reading is

~~~math
            I(V;C\mid A)\ge M(z-\tau-\epsilon-o(1))_+ .
~~~

At the same time the support relevant to a single slot limits the total input entropy. Introduce the comparison probability $Q_A(i)=(\mathbf1_{T_A}(i)+a)/(m(z_A+a))$. The mass of $P_A$ off $T_A$ is at most $a$. Hence

~~~math
 \begin{aligned}
 h_b&\le\ln m+\mathbb E\ln(z_A+a)+a\ln(1/a)
                                      -\mathbb E D(P_A\Vert Q_A),
 \\ \mathsf H(W)&\le b\ln m+(j-b)h_b-I(V;C\mid A).
 \end{aligned}                                                       \tag{4}
~~~

The second line uses subadditivity separately on the two parts of the suffix. Since $b=O(\kappa j)$, Jensen gives

~~~math
 \frac{\mathsf H(W)-j\ln m}M
   \le\lambda\ln(z+a)-(z-\tau)_+
         +O(\kappa+\epsilon+a\ln(1/a))+o(1).
~~~

Send the errors to zero. Maximizers stay away from zero since $\lambda>0$. The derivative on each side of $\tau$ gives the stated unique maximizer. This proves (2).

## Sharpness on an interval

Use the first $`w=\lfloor z_*m\rfloor`$ sites of the interval. The probability of staying there is $`\exp(j\ln z_*+o(M))`$ with either sampling rule. Divide out the starting power. Every resulting sum is an algebraic integer bounded by $j\max(1,|z|)^w$ at an embedding with image $z$ of the unit. Split complex coordinates into real and imaginary parts and partition into cubes of side $1/3$. Two distinct integers in one cube would have difference of absolute norm below one. Thus there are at most

~~~math
                 \exp(wH+O(d\ln(6m)))=\exp(z_* M+o(M))
~~~

values, also after reduction. Their $N$ largest masses recover at least $`\exp(-(z_*-\tau)_+ M-o(M))`$ of the restricted probability. This proves the matching lower bound.

## A sharp inverse constant

Suppose $j\to\infty$, $j=o(m)$ and at an eligible prime a set of at most $\exp(Aj+o(j))$ targets captures probability at least $\exp(-Bj-o(j))$ for fixed $A,B\ge0$. Then there is a nontorsion unit reducing to $x$, of degree at most $n/20$, with

~~~math
       \boxed{\displaystyle H\le (C(A,B)+o(1))\frac jm,\qquad
       C(A,B)=
       \begin{cases}
          A+B&A+B\le1,
          \\ e^{A+B-1}&A\le1\le A+B,
          \\ Ae^B&A\ge1 .
       \end{cases}}                                                  \tag{5}
~~~

Indeed if $\gamma\ge c j/m$ for some fixed $c>C(A,B)$ on a subsequence, use $\sigma=cj/m$ in (1), enlarging the target budget to have log size $Aj+o(j)$ if needed. We have $c>A$. The upper bound per slot is

~~~math
       \max_{0\lt z\le1}\{\ln z-(cz-A)_+\}<-B .
~~~

For $A\ge1$ the maximum is $\ln(A/c)$. For $A<1$ it is $A-c$ if $c\le1$ and $A-1-\ln c$ otherwise. This proves the strict inequality and hence (5), since the cap $1/100$ is eventually too large. At $c=C(A,B)>0$ the maximum equals $-B$. Thus each positive constant is attained at the level of the exponent along any sequence of units with $H\to0$ on sufficiently long intervals by taking $mH/j\to C(A,B)$ in the sharpness result.

## A first crossing using only ordinary subsets

Use all $n$ powers with positive signs, and let $k=k(p,x)$ be the **least** $1\le j\le n$ such that

~~~math
        \text{some }8^j\text{ or fewer residues contain the sums of at least }
                     2^{-j}\binom nj\text{ of the }j\text{-subsets}.   \tag{6}
~~~

There is always such a $j$, for example $n$. We can instead count lists with replacement against $2^{-j}n^j$. All conclusions hold separately for either crossing. At every sufficiently large eligible input,

~~~math
 \boxed{\displaystyle
       \frac kn\gg\max\left(
           \frac n{\mathop{\mathrm{ord}}_p(x)},
                  \left(\frac{\ln\ln n}{\ln n}\right)^3\right).}       \tag{7}
~~~

Indeed for each fixed $j$ a specified sum occurs with probability at most $1/(n-j+1)$ by revealing all but the last position. Hence $k\to\infty$. On any subsequence with $k=o(n)$, (5) gives a unit with $H\le(2\ln 8+o(1))k/n$. For $`r=\mathop{\mathrm{ord}}_p(x)`$,

~~~math
             (n-1)\ln 2\le\ln p\le
             \ln|\mathop{\mathrm{Norm}}(\beta^r-1)|\le d\ln 2+rH.
~~~

Use $d\le n/20$ and the [degree lower bound](three-neighbouring-counts-of-ordinary-subsets.md#a-lower-bound-and-an-abel-comparison) to get (7). This subsequence argument suffices since the maximum is at most one.

On the long interval reductions with $m=n$, $\sigma=H$ and $d\ln(6n)=o(nH)$ from (1), assuming $nH\to\infty$, we have

~~~math
                      \frac{2k\ln 8}{nH}\longrightarrow1.            \tag{8}
~~~

For the upper estimate choose $j$ with $nH/j\to c$ just below $2\ln 8$ and above $\ln 8$. The limit in (1) per slot is $\ln((\ln 8)/c)>-\ln 2$. For the lower estimate, if $nH/k$ exceeds $2\ln 8$ by a fixed margin, take $\sigma=c'k/n\le H$ with $c'$ fixed strictly between them. The upper bound of (1) now contradicts (6) at $j=k$. This covers $k=o(nH)$ as well and uses no monotonicity of the test.

Consequently **uniform exponential growth of ordinary subset sums is equivalent to a positive uniform lower bound on $k/n$**. Indeed a sequence with $k=o(n)$ gives units of vanishing log measure by (5), which rules out uniform growth by the [fixed-density comparison](one-fixed-density-and-the-square-of-the-endpoint-distance.md#comparing-two-finite-cyclic-minima). If uniform growth fails, the [long reductions at every sufficiently large bit length](the-curvature-of-ordinary-subset-counts-on-a-growing-box.md#the-reductions-and-what-is-measured-on-them) have $H\to0$ and meet all the conditions of (8). There $nH$ is asymptotic to the log number of distinct sums of **all** subsets. It suffices to prove the positive lower bound at any unbounded sequence of bit lengths.

The [position theorem](from-real-moments-to-the-positions-in-a-list.md#one-list-at-the-first-crossing) gives a further necessary condition on the subsets in (6) at this first crossing. The uniform bound on $k/n$ remains open.
