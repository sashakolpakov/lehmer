# How far a stationary sign repair must carry information

Let $\alpha$ be a nontorsion algebraic unit, $H=\log M(\alpha)$, and $d=[\mathbb Q(\alpha):\mathbb Q]$. Let $D_m$ be the fewest changes needed to turn a fair width-$`m`$ sign word into a ternary word evaluating to zero at $\alpha$. Concatenation proves that $\delta_\alpha=\lim_m m^{-1}\mathbb E D_m$ exists. A small $\delta_\alpha$ forces large algebraic carries and dependence on distant input signs. The latter can be quantified using every neutral conjugate simultaneously in the Salem case. [Repair definition and bounds in terms of measure](how-many-coefficients-of-two-random-sign-words-must-change-at-one-prime.md)

## Exact stationary formulation

Use the directed graph of algebraic integer carries with edges $c\mapsto(c+y)/\alpha$ labeled by $`y\in\{-1,0,1\}`$. Retain only states lying on a finite path from zero back to zero, and edges on such paths. A stationary joining here is a joint stationary law of a two-sided iid fair sign input $E_j$ and a labeled path $(C_j,Y_j)$ in this graph. Then

```math
                \delta_\alpha=\inf\Pr(E_0\ne Y_0).                       \qquad (1)
```

For one direction take independent input blocks of length $m$, repair each optimally and join the zero-to-zero paths. Randomize the block phase uniformly to obtain stationarity, with mean edit fraction $\mathbb E D_m/m$. For the converse, in any stationary joining choose a finite set of states of mass $1-\epsilon$ or more. Fix connecting paths from zero to each and back, padding them at the zero end with zero loops to have a common length $l$. In a length-$`m`$ sample keep the middle path from time $l$ to time $m-l$ and use the connecting paths at the two ends when both boundary states belong to the finite set. Otherwise output zeros. The expected fraction of changes is at most $\Pr(E_0\ne Y_0)+2l/m+2\epsilon$. This proves (1), and does not require a causal decoder.

If $\alpha$ has no conjugate on the unit circle, the trimmed graph is finite. In an embedding $z=\sigma\alpha$, expanding carries are bounded by $1/(|z|-1)$ using the past, and contracting carries by $1/(1-|z|)$ using the future. The algebraic integer lattice has only finitely many points in the resulting bounded box. Compactness of the stationary joining laws therefore gives an attaining joining. With neutral conjugates the same conclusion holds precisely if some sequence of block-repair joinings approaching the infimum has tight one-site carry laws on the countable trimmed graph. Tightness and stationarity give compactness on every finite time window, and the limit preserves the edge constraint and edit cost. Conversely the finite-set splicing construction applied to an attaining joining gives such a sequence: outside its two boundary strips the carry equals the sampled stationary carry or zero. The strips have vanishing fractional length by choosing $m$ after $l$.

Even without a preview constraint, the stationary carry has Shannon entropy at least $d(\log2-h(\delta))$ when $\delta=\Pr(E_0\ne Y_0)<1/2$ and $h$ denotes binary entropy in nats. A quantitative statement applies to a finite set $S$ of carry states. Let $\epsilon=\Pr(C_0\notin S)$, and replace every state outside $S$ by a single symbol to obtain $C'_j$. For $\delta+\epsilon<1/2$ one has
```math
 h(\epsilon)+(1-\epsilon)\log|S|\ \ge\ \mathop{\mathrm{Ent}}(C'_0)
 \ \ge\ \mathop{\mathrm{Ent}}(C'_d\mid C'_0)
 \ \ge\ d\max\{\log2-h(\delta+\epsilon),
                        (1-2\epsilon)\log2-h(\delta)\}.
```

To prove this, divide a segment of $Jd$ input signs into $J$ adjacent blocks of length $d$ and observe the $J+1$ quantized boundary carries. Whenever both ends of a block lie inside $S$, their values determine the ternary output polynomial uniquely: the difference of two such polynomials would vanish at $\alpha$ in degree less than $d$. Predict the input on that block by replacing any zero output digit by a fixed sign. If at least one endpoint was discarded, predict by independent fair signs. The unconditional error per digit, averaged over the block, is at most $\delta+\epsilon$, since the probability of a discarded endpoint is at most $2\epsilon$. Binary Fano, the chain rule and concavity bound the conditional input entropy by $Jd h(\delta+\epsilon)$. Equivalently one can charge each discarded block its full entropy $d\log2$; this costs at most $2\epsilon Jd\log2$, and the known blocks can be recovered from their predictions and a binary error vector having mean density at most $\delta$ (put zero in this vector on discarded blocks). This gives the second displayed lower bound. The unconditional input entropy is $Jd\log2$, whereas the entropy of the observed boundary states is at most $`\mathop{\mathrm{Ent}}(C'_0)+J\mathop{\mathrm{Ent}}(C'_d\mid C'_0)`$ by stationarity. Letting $J\to\infty$ proves both estimates. Increasing $S$ to all states and using $`\mathop{\mathrm{Ent}}(C_0)\ge\mathop{\mathrm{Ent}}(C'_0)`$ gives the full factor $d$ even for a countably infinite graph. Thus a small edit rate requires exponentially many statistically occupied carry states and substantial uncertainty in their successors $d$ steps later.

## Small edit rates force the carries to leave every small disk

Consider a stationary joining with error probability $\delta>0$. Write $C(z)=\sigma C_0$ and $a_z=|\log|z||$. Define $\Lambda_z=\min(\delta^{-1},a_z^{-1/2})$, with the second entry infinite when $|z|=1$. For every center $w\in\mathbb C$ and radius $R\ge0$ with $1+R\le\Lambda_z$,

```math
       \Pr(|C(z)-w|\le R)\le C\big((1+R)/\Lambda_z\big)^{1/6},\qquad
       \mathbb E\log^+|C(z)|\ge\log\Lambda_z-C .                         \qquad (2)
```

The constants are absolute. For $1\le k\le\Lambda_z^2$, the iid sum $S_k=\sum_{j<k}z^jE_j$ satisfies $\sup_v\Pr(|S_k-v|\le s)\le C(s+1)/\sqrt k$. Indeed the moduli of the coefficients are between $e^{-1}$ and $e$. One real projection has variance at least $ck$, since the two orthogonal projection variances sum to $\sum|z^j|^2$. The one-dimensional Berry–Esseen inequality on that projection gives the stated uniform interval bound. The mean absolute difference between $S_k$ and the corresponding repaired sum is at most $2e k\delta$. If the carries at times zero and $k$ both belong to the disk around $w$, the repaired sum $z^k\sigma C_k-\sigma C_0$ belongs to the disk of radius $(1+e)R$ around $(z^k-1)w$. Enlarging the latter disk by $s=k^{3/4}\sqrt\delta$ and applying Markov's inequality to the edit error bounds the probability of both visits by

```math
                   C\big((R+1)/\sqrt k+\sqrt\delta\, k^{1/4}\big).
```

Put $T=\lfloor(R+1)^{4/3}\Lambda_z^{2/3}\rfloor$. The squared probability of one visit is at most the expected square of the empirical visit fraction in $T$ consecutive times. Bound the diagonal by $1/T$ and sum the preceding two-visit estimate over the time lags. This gives $`1/T+C((R+1)/\sqrt T+\sqrt\delta\,T^{1/4})`$, which is $O(((R+1)/\Lambda_z)^{1/3})$. Constants cover the smallest $T$. To obtain the logarithmic estimate take $w=0$, integrate the small-ball bound at $R=e^u$ over $0\le u\le\log\Lambda_z$, and use the trivial probability bound on the last bounded interval. The integrated loss is bounded by an absolute constant.

In particular a neutral embedding requires typical carries on a scale at least $\delta^{-1}$ in the precise small-ball sense of (2). Averaging the logarithmic bound over embeddings gives a lower bound on the expected absolute logarithmic Weil height of the integral carry. For a degree-$`d`$ Salem unit and $\delta\le\sqrt H$, this lower bound is

```math
       \frac{d-2}{d}\log(1/\delta)+\frac1d\log(1/H)-C.
```

Such edit rates are available along a hypothetical sequence $H\to0$, since $\delta_\alpha\le C H\log(1/H)$ and block joinings approach that rate. Thus uniform boundedness of carry heights would already exclude this coding scenario.

## The expanding and contracting real coordinates in a Salem sequence

For the tiled joinings the expanding embedding has the exact representation $\sigma C_0=\sum_{j\ge1} z^{-j}Y_{-j}$, and the contracting one has $\sigma C_0=-\sum_{j\ge0}z^jY_j$. These identities hold also for general stationary finite-valued-at-each-sample carry laws: the boundary term in a finite iteration vanishes in probability by stationarity and geometric contraction, while the digit sum converges absolutely. Replacing the output signs in either expression by the iid input gives a coupling with expected absolute difference at most $2\delta/\big||z|-1\big|$.

For Salem numbers tending to one, scale the expanding coordinate by $\sqrt{e^{2H}-1}$ and the contracting coordinate by $\sqrt{1-e^{-2H}}$. For $\delta=o(\sqrt H)$ the total mean coupling error in the scaled pair is $O(\delta/\sqrt H)=o(1)$. The two iid filters are independent since one uses the past and the other the future. Each has variance one, its largest coefficient goes to zero, and its characteristic function tends to $e^{-t^2/2}$ by the expansion of $\log\cos(tu)$ at zero and the square sum of the coefficients. The pair of coordinates of the same algebraic carry therefore converges in distribution to two independent standard normal variables. This conclusion is conditional on the existence of small Salem numbers.

## A causal decoder pays more than a two-sided repair

Suppose there is an integer $L\ge0$ such that each $Y_j$ depends measurably only on the input through time $j+L$ and on auxiliary randomness independent of the entire input. There is no bound on past memory or on the number of decoder states. Then at every contracting conjugate $z$, with $r=|z|<1$,

```math
               \delta\ \ge\ \frac{r^L}{2\sqrt3}
                                  \sqrt{\frac{1-r}{1+r}} .                 \qquad (6)
```

Indeed a nontorsion unit has an expanding embedding. There the past filter reconstructs the algebraic carry $C_0$ from the full past output. The inverse on the countable image of the embedding is measurable, so the contracting coordinate of this same carry is measurable with respect to the entire auxiliary randomness and the input through time $L-1$. In the contracting filter replace output by input: the mean error in the unnormalized sum is at most $2\delta/(1-r)$. Subtract the known first $L$ future input terms. The remaining tail $\sum_{j\ge L}z^j E_j$ is independent of all information determining the predictor and is symmetric about zero. For any symmetric random vector $X$, $\mathbb E|X-u|\ge\mathbb E|X|$ for deterministic $u$, by convexity, and this extends to an independent random predictor. For $S=\sum_{j\ge0}z^jE_j$ we have $\mathbb E|S|^2=(1-r^2)^{-1}$ and $\mathbb E|S|^4\le3(\mathbb E|S|^2)^2$ by expansion. Hölder gives $\mathbb E|S|\ge(3(1-r^2))^{-1/2}$. The unavoidable tail prediction error is therefore at least $r^L(3(1-r^2))^{-1/2}$, proving (6).

In particular, causal repair for a real Salem source with $H\to0$ costs at least $c\sqrt H$, even if the decoder can retain arbitrary information from the past. Any decoder achieving the two-sided estimate $\delta\le C H\log(1/H)$ must have

```math
            L\ \ge\ H^{-1}\big(\tfrac12\log(1/H)
                               -\log\log(1/H)-O(1)\big).
```

The same bound applies to past lookback for a decoder with unlimited access to future inputs but only a bounded number of past inputs. Reverse the time index, send $\alpha$ to $1/\alpha$ and reverse the carry recursion (equivalently, use the contracting projection to recover the state from future outputs and isolate the independent tail of the expanding input filter). The Salem pair has the same modulus ratios in the two directions.

For the scalar causal control problem the square-root cost is attainable. Take $B=(1-r^2)^{-1/2}$, start from $X_0=0$, and run $X_{j+1}=(X_j+Y_j)/r$ with real $0<r<1$ near one. Keep $E_j$ unless it would leave $[-B,B]$, in which case flip it. The flip then occurs only when $E_j$ points outward and $|X_j|\ge rB-1$. The inward step stays in the interval since $(1-r)B\le1$ and $rB\ge1$. Writing $I_j$ for the flip indicator, the squared update and the independence of $E_j$ from $X_j$ give
```math
 4\sum_{j\lt n}\mathbb E(|X_j| I_j)
     =n+(1-r^2)\sum_{j\lt n}\mathbb E X_j^2-r^2\mathbb E X_n^2
     \le 2n.
```

Thus the expected flip fraction is $O(\sqrt{1-r^2})$ uniformly in the horizon. The reciprocal expanding coordinate can be formed from the same outputs by the stable past recursion. This real-state relaxation allows a continuous carry and imposes no algebraic integrality or exact block closure.

## One preview bound using all contracting conjugates

In every degree and signature, a decoder of preview $L$ as above satisfies

```math
       C\delta\sqrt{\log(e/\delta)}
           \ \ge\ \sqrt{1-e^{-2H}}\,e^{-LH}.                             \qquad (7)
```

For a hypothetical sequence of nontorsion units with $H\to0$, any decoder attaining the known two-sided accuracy $\delta\le C_0 H\log(1/H)$ therefore needs
```math
        L\ \ge\ H^{-1}\big(\tfrac12\log(1/H)
                      -\tfrac32\log\log(1/H)-O_{C_0}(1)\big) .
```

To prove (7), put $a_j=\mathbb E[E_0(E_j-Y_j)]$. By stationarity and the subgaussian estimate proved below, $\sum_j |a_j|^2\le C\delta^2\log(e/\delta)$. The preview hypothesis makes $a_j=0$ for $j<-L$. At any contracting conjugate $z$, the past expanding output recovers $C_{-L}$ using inputs through time $-1$ and the independent randomness. The contracting projection of this carry is bounded and independent of $E_0$. Multiply its future-filter identity by $E_0$, take expectations, and use the iid input correlations. This gives
```math
           \sum_{j\ge-L}a_j z^{j+L}=z^L .
```

The analytic function $D(w)=w^L-\sum_{j\ge-L}a_j w^{j+L}$ thus belongs to the Hardy space $H^2$ and vanishes at every contracting conjugate. Let $B$ be their finite Blaschke product, with coefficients $b_j$. The roots of the minimal polynomial are distinct, so division by these factors gives $D\in B H^2$. Since $\alpha$ is a unit, $|B(0)|=\prod_{|z|<1}|z|=e^{-H}$. The functions $B(w)w^j$ are an orthonormal basis of $BH^2$ by the boundary modulus of $B$. Projection of $w^L$ therefore gives
```math
       \sum_j |a_j|^2
          \ge {\rm dist}(w^L,BH^2)^2
          =1-\sum_{j=0}^L|b_j|^2 .
```

Write $u=B(0)$, $F(w)=(u-w)/(1-\bar u w)$, and $\omega=F\circ B$. The disk map $F$ is its own inverse, so $B=F\circ\omega$. The finite inner function $\omega$ vanishes at zero; its nonnegative powers are orthonormal in $H^2$, because the constant coefficient of any positive power is zero and its boundary modulus is one. Composition with $\omega$ therefore preserves polynomial $H^2$ norms. The coefficients through degree $L$ of $F\circ\omega$ see only those through degree $L$ of $F$. Taking the norm after truncation gives
```math
       \sum_{j=0}^L |b_j|^2\le
       \sum_{j=0}^L |[w^j]F(w)|^2
             =1-(1-|u|^2)|u|^{2L}.
```

Substituting $|u|=e^{-H}$ gives (7). The proof uses the product of every contracting modulus, so the estimate survives when the contraction is distributed among many conjugates. Time reversal gives the analogous bound on past lookback.

## Long-range dependence on the input seen by neutral conjugates

For a stationary joining obtained by independently tiling width-$`m`$ zero-return repairs, put $Z_j=E_j-Y_j$ and $a_h=\mathbb E[E_{-h} Z_0]$. These coefficients vanish for $|h|\ge m$, because the input and repairs from different blocks are independent conditional on block phase, with centered input signs. At **every** conjugate $z$,

```math
          \sum_{h\in\mathbb Z}a_h z^h=1,\qquad
          \big(\sum_h|a_h|^2\big)^{1/2}
                    \le C\delta\sqrt{\log(e/\delta)} .                   \qquad (3)
```

Indeed multiply the within-block identity $\sum_j z^j Z_j=\sum_j z^j E_j$ by $z^{-i}E_i$, take expectation, and average over the $m$ input indices $i$. For the second bound, take an arbitrary finitely supported real unit vector $v$. The sum $S=\sum_h v_h E_{-h}$ is subgaussian by independence, while $|Z_0|\le2$ and it vanishes off the edit event. Thus $|\sum_h v_h a_h|\le2\mathbb E[|S|1_{\rm edit}]\le C\delta\sqrt{\log(e/\delta)}$, by integrating $\min(\delta,2e^{-t^2/2})$ over $t$. This estimate does not require the edit event to be independent of $S$.

At any neutral conjugate, Cauchy–Schwarz bounds the part of (3) on $|h|\le T$ by $`C\sqrt{2T+1}\,\delta\sqrt{\log(e/\delta)}`$. For a Salem unit of degree $d\ge4$ and $H\le1$ there is the stronger conclusion: for sufficiently small $\delta$, whenever

```math
          T\log(2T)\le c\,\frac{d}{\delta^2\log(e/\delta)},\qquad T\ge1,
```

one has $\sum_{|h|>T}|a_h|\ge1/2$. In particular at finite width

```math
                d\le C m\log(2m)\,\delta^2\log(e/\delta).                 \qquad (4)
```

A repair implemented from only the input signs at distances at most $T$, the block phase, and independent randomness has $a_h=0$ outside that range, so such a local rule cannot meet the displayed radius and distortion simultaneously. This is a restriction on the necessary dependence of accurate block repairs on remote signs.

To prove it, average (3) over the $d-2$ neutral conjugates and denote their normalized power sum by $b_h$. For all integers $T\ge1$,

```math
                   \sum_{|h|\le T}|b_h|^2\le
                            C\big(1+T\log(2T)/d\big).                    \qquad (5)
```

Here is the discriminant estimate. Reflect the single exterior root to its inverse, writing $v_i$ for the resulting $d$ disk points, and $z_i$ for the original roots. For $i\ne j$ the inequality $|1-v_i\bar v_j|\ge |z_i-z_j|/(\max(1,|z_i|)\max(1,|z_j|))$ and the nonzero integral discriminant give $\prod_{i\ne j}|1-v_i\bar v_j|\ge e^{-2(d-1)H}$. Set $\rho=e^{-1/T}$. Using $|1-\rho w|\ge\sqrt\rho |1-w|$ for $|w|\le1$ off the diagonal and $1-\rho$ on the diagonal gives

```math
 \sum_{h\ge1}\frac{\rho^h}{h}\big|\sum_i v_i^h\big|^2
 =-\sum_{i,j}\log|1-\rho v_i\bar v_j|
 \le C(d\log(2T)+dH+d^2/T).
```

For $1\le h\le T$ the folded power sum differs from $(d-2)b_h$ by $2e^{-hH}$. Removing these terms, multiplying the preceding bound by $eT$ and dividing by $(d-2)^2$ proves (5); negative indices are conjugates and $b_0=1$. The short-lag part of the averaged interpolation is bounded by the product of the norms in (3) and (5). The displayed hypothesis makes it at most $1/2$, and $|b_h|\le1$ bounds the remaining part by the claimed absolute tail. Taking $T=m$ proves (4). The estimates allow the degree, carry heights and decoding range to grow, so they do not supply an unconditional Mahler gap.

## An online and offline comparison in the prime cycle

At an $m$-bit prime $p$ and a prescribed multiplier $x$ of order greater than $m^{4/3}$, start at $c=0$ and apply $c\mapsto x^{-1}(c+y)$ with ternary digits $y$. The input signs $e$ are independent and fair, and using $y$ costs $1_{y\ne e}$. Require the terminal state to be zero on every input. Write $d_{m,p,x}$ for the expected minimum cost divided by $m$ when the entire input is known. Write $u_{m,p,x}$ for the minimum expected cost divided by $m$ when each output must be chosen after seeing only the input through its current position. The second quantity is an ordinary finite-horizon dynamic program. Starting with $V_0(0)=0$ and $V_0(c)=+\infty$ elsewhere, it is $V_m(0)/m$, where
```math
  V_{j+1}(c)=\frac12\sum_{e=\pm1}\ \min_{y\in\{-1,0,1\}}
         \big(1_{y\ne e}+V_j(x^{-1}(c+y))\big).
```

For instance at $m=5,p=19,x=2$, the multiplier has order $18$ and eleven of the $3^5$ ternary words return. Enumerating the nearest returning words for all $32$ sign inputs gives $d_{5,19,2}=23/80$. Both the displayed state recursion and an independent recursion on the prefixes of those eleven words give $u_{5,19,2}=7/20$.

Lehmer's conjecture is equivalent to the existence of a constant $K<\infty$ for which
```math
   \liminf_{m\to\infty}\Pr_p
         \{\exists x:\ {\rm ord}_p(x)>m^{4/3},\quad
                         u_{m,p,x}>K d_{m,p,x}\}=0.                     \qquad (8)
```

In fact under a uniform Mahler gap the probability in (8) decays exponentially at some $K$. The two-word edit theorem supplies $\eta,c>0$ for which two independent sign words can both be repaired with at most $\eta m$ edits at any one eligible mark with probability at most $e^{-cm}$ over all words and primes. If at a particular prime a prescribed eligible $x$ has $d_{m,p,x}<\eta/2$, then the 1-Lipschitz distance to its set of returning ternary words is at most $\lfloor\eta m\rfloor$ for each independent input with probability $1-O(e^{-c'\eta^2m})$, by bounded differences. Fixing this same $x$ for both words shows that the fraction of primes with any such $x$ is exponentially small. On the other primes $u_{m,p,x}\le1\le (2/\eta)d_{m,p,x}$ at every eligible mark. [Two-word edit criterion and its exponential bound under a gap](how-many-coefficients-of-two-random-sign-words-must-change-at-one-prime.md#transfer-of-the-edit-test)

Conversely, if the gap fails, take a fixed nontorsion unit with arbitrarily small $H>0$. Every native finite-horizon causal policy that guarantees a return gives a stationary tiling of its independent width-$`m`$ runs with randomized phase. It is still causal since the phase and policy randomness can be sampled independently of the iid input. Thus (7) at $L=0$ gives a lower bound $c\sqrt{H/\log(e/H)}$ for its expected edit fraction, uniformly in $m$. The finite-horizon offline cost converges to $\delta_\alpha\le C H\log(1/H)$. For any prescribed $K$, first choose $H$ so that the lower bound exceeds $2K C H\log(1/H)$, then take $m$ sufficiently large for this fixed source.

Once $m^{\deg\alpha}e^{(m-1)H}<2^{m-1}$ the entire set of width-$`m`$ native returning ternary words agrees with that at every scalar reduction of $\alpha$ modulo every $m$-bit prime. Indeed the absolute norm of a nonzero ternary value is at most the left side, so no such prime divides it. Equality of terminally accepted words identifies both costs exactly: even an adaptive policy is just a rule from the observed input prefixes to output digits, whose resulting full output must be accepted. A positive source-dependent fraction of the primes has an eligible reduction at every sufficiently large width, by the fixed-field degree-one prime count and the norm bound for low orders. Each of these primes has $u_{m,p,x}>K d_{m,p,x}$ at that reduction. This proves (8). [Degree-one primes and multiplicative orders](three-ordinary-subset-sums-at-one-random-prime.md#three-estimates-for-the-probability)

At the algebraic sources themselves the equivalent condition is boundedness over nontorsion integral units of the ratio of the optimal stationary causal edit cost to $\delta_\alpha$. A gap makes the denominator uniformly positive by the arbitrary-mask atom bound and the count of edit patterns, and the all-zero online output costs one. In the absence of a gap the ratio diverges along any sequence $H\to0$ at least as $c/[\sqrt H\log^{3/2}(1/H)]$. Proving a bounded ratio for the prime experiments in (8) is still open.

## An explicit lower bound on the comparison constant

At the golden ratio $\phi$, the limiting online cost is exactly $1/3$. For increasing powers, the five possible zero-return carries are $A=0$, $B_s=s(\phi-1)$, $C_s=s$, where $s=\pm1$. From $A$ one may emit zero and stay, or emit $s$ to reach $B_s$. From $B_s$ one must emit $s$ and reach $C_s$. From $C_s$ one may emit $-s$ to reach $A$ or zero to reach $B_s$. These follow directly from $c\mapsto(c+y)/\phi$ and the two conjugate bounds on a returning carry. Set $v(A)=0$, $v(B_s)=1/3$, $v(C_s)=1/6$. At each state $c$,
```math
 \tfrac12\sum_{e=\pm1}\min_{c\xrightarrow{y}c'}
       \big(1_{e\ne y}+v(c')\big)=1/3+v(c).
```

Summing this Bellman equality as an inequality for any feasible causal policy gives minimum mean cost at least $1/3$ per site since its endpoint potentials agree. At widths divisible by three, take successive cycles $s,s,-s$, where $s$ matches the first input in each triple. The two forced choices cost one edit on average per triple. Padding at most two sites gives the same limiting mean at all widths. The offline mean is exactly $2931/15661$ by the finite-state calculation. Hence any $K<15661/8793$ in (8) fails on at least half the primes in the limit, from the quadratic splitting and order count. [Offline golden-ratio computation and the prime transfer](how-many-coefficients-of-two-random-sign-words-must-change-at-one-prime.md#an-exact-tolerance-that-already-fails-on-half-the-primes)

This obstruction persists for every fixed positive preview in unbounded degree. For $q$ a power of two and $\beta=\phi^{1/q}$, the first $q$ powers are independent over $\mathbb Q(\phi)$. A return is therefore exactly a return in every one of the $q$ position classes separately at $\phi$. The finite offline costs add across those words. If $L<q$, an online policy with preview $L$ sees no next input of the same class, and all other classes can be supplied as independent auxiliary randomness. Its expected cost on each class is at least the causal minimum for that class, and isolated causal policies attain the sum. The same limiting ratio follows for each fixed $q>L$. [Irreducibility, degree and eligible prime reductions for these radicals](how-accurately-four-balanced-subsets-can-agree-near-roots-of-unity.md#the-exact-test-at-nearby-algebraic-conjugates)
