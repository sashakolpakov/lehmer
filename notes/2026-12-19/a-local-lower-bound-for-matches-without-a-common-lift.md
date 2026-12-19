# A local lower bound for matches without a common lift

The sharp normal lower bound for one coefficient holds under a condition on the change of dimension in the [endpoint projections](the-entropy-and-the-first-two-differences-at-ordinary-cuts.md#notation-and-result). It suffices that the log support of the binary sums be small compared with $ND^2\ln(1/D)$. We need no algebraic number at which all the modular returns vanish.

The proof retains both projected readings as part of the state, and follows their actual changes with the cut. The forward and reverse maps can have different singular values. We pair reflected cuts to account for this difference. A second ingredient is a Gaussian identity obtained by independently thinning the random displacement.

## The finite quantities and the bound

Use the [integer counts](an-integer-test-against-one-row-of-pascals-triangle.md#standalone-question) at an odd prime $p$ of bit length $n$ with a multiplier $y$ of order at least $n$. Write $N=n+1$, let $B_N(y)$ be the set of binary sums on $1,y,\ldots,y^{N-1}$, and put

~~~math
 \begin{gathered}
  D=1-L(1)/L(0),\qquad K=ND^2,\qquad h=\pi D^2/4,\qquad
  G(v)=2\Phi(-\sqrt v),
  \\ J(m)=\frac{\sum_z N_m(z)L(z)}{4^m L(0)},\qquad
  pb=\frac{\sum_z L(z)}{L(0)} .
 \end{gathered}
~~~

Here $\Phi$ is the standard normal distribution function. For (1) and its proof we take sequences with $D\to0$.

**Theorem.** Suppose $\ln|B_N(y)|=o(K\ln(1/D))$. For positive integer lengths $m$ with $mh\le10^{-3}$,

~~~math
                  \boxed{J(m)\ge G(mh)-o(1).}                        \tag{1}
~~~

It also suffices to assume $\ln(pb)=o(K\ln(1/D))$. More generally we prove (1) under the following dimension condition. At width $j$ take the integer kernel of the reading on $j$ consecutive positions, and in this kernel the greatest-rank minimizing lattice $M_j$ for

~~~math
            \ln\det M+\tau(j-\mathop{\mathrm{rank}}M).
~~~

Use covolume in the real span and write $`k_j(\tau)=j-\mathop{\mathrm{rank}}M_j`$. The condition is that for arbitrarily large fixed $\tau$,

~~~math
        k_{\lfloor cN\rfloor}(\tau)-k_N(\tau)=o(K)
                        \qquad\text{for every fixed }0\lt c<1.           \tag{2}
~~~

In particular the [one-coefficient statistic](a-sharp-bound-from-one-coefficient-of-the-match-series.md#the-bound-and-its-conditional-sharpness) satisfies

~~~math
   J(m)+1000mD^2\ \ge\ q_*-o(1),\qquad
   q_*=\min_{v\ge0}\big(G(v)+(4000/\pi)v\big)
~~~

under (2). Indeed a value below one requires $`mh<\pi/4000`$. A violation by a fixed amount below $`q_*`$ as $m\to\infty$ would therefore require both $\ln|B_N(y)|$ and $\ln(pb)$ to be at least a positive multiple of $K\ln(1/D)$ eventually, by passing to subsequences. We leave the unrestricted lower bound for this statistic open.

### An unconditional version with one extra count

Let $F_N=\ln(4^N/N_N(0))$ be the negative log return probability on the full word. For every prime and eligible multiplier, uniformly as $m\to\infty$,

~~~math
   \boxed{\displaystyle
     J(m)+1000mD^2+\frac{mF_N}{N\sqrt{\ln m}}\ \ge\ q_*-o(1).}
~~~

If growth fails, the left side can be $`q_*+o(1)`$ at arbitrarily large primes for each large $m$, with the error tending to zero as $m\to\infty$. In fact $\sqrt{\ln m}$ can be replaced throughout by any positive function tending to infinity more slowly than $\ln m$.

To prove the lower bound suppose along a sequence that the left side is below $`q_*<1`$. We have $mD^2\ll1$ and also $mD^2\gg1$ by the [all-length loss bound (1)](a-square-root-bound-for-the-loss-of-all-matches.md#statement), since $`1-J(m)\ge1-q_*>0`$. Thus $K\asymp N/m$ and $\ln(1/D)\sim(\ln m)/2$. The last term forces $F_N=o(K\ln(1/D))$ and $\ln|B_N(y)|\le96F_N$ by the [largest atom comparison](the-exact-price-of-one-more-bit-at-every-cut-of-an-ordinary-return.md#the-finite-inequality). Apply (1) to the first two terms, which proves the bound by subsequences.

Under failure of growth use the [attainment proof for one coefficient](a-sharp-bound-from-one-coefficient-of-the-match-series.md#why-the-upper-bound-would-be-attained-under-failure). It gives the first two terms summing to $`q_*+o(1)`$ using a unit of log measure $O(1/m)$ at arbitrarily large admitting primes. In that construction $F_N/N=O(1/m)$ by the return cost bound after choosing the primes sufficiently large at fixed $m$. Thus the extra term tends to zero.

### Why the size assumptions suffice

Use the [endpoint and dimension estimates (3)](the-entropy-and-the-first-two-differences-at-ordinary-cuts.md#inputs-and-the-estimate-with-changes-in-dimension). For $j=\lfloor cN\rfloor$ the columns of the orthogonal projection $P_j$ off the span of $M_j$ have norms at most $C_cD$, by padding from either end. At any sufficiently large fixed threshold the [binary atom comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) at $\ln\sqrt2$, followed by increasing the threshold, gives $\ln\det M_j\ll_\tau\ln|B_N(y)|$. The projected integer lattice has covolume reciprocal to the determinant of the saturation of $M_j$. Thus $k_j$ independent columns have volume at least $1/\det M_j$, and Hadamard gives

~~~math
                 k_j\ln(1/(C_cD))\le\ln\det M_j .
~~~

This proves (2) under the support hypothesis. Also $K\to\infty$ and $m=o(N)$ in the theorem. Indeed the [endpoint result (14)](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#a-lifting-unit-from-the-endpoint-norms) supplies a nontorsion unit of degree $O(K)$ with positive log measure tending to zero, impossible at bounded degree by finiteness of the possible minimal polynomials. This use of the endpoint result needs no identification of the modular returns.

For $l=\lfloor N/8\rfloor$, the [character weights](a-large-constant-character-forced-by-agreement-with-the-binomial-tails.md#high-moments-of-a-positive-character-product) are nonnegative and at most $b$. The uniform average of the product of cosine squares is $\mathcal R_l=N_l(0)/4^l$. Hence by the [ordinary match bound (1)](a-sharp-order-lower-bound-for-matches-of-ordinary-binary-subsets.md),

~~~math
                     c_0e^{-C_0K}\le J(l)\le pb\,\mathcal R_l.
~~~

The [largest atom comparison](the-exact-price-of-one-more-bit-at-every-cut-of-an-ordinary-return.md#the-finite-inequality) gives $\ln|B_l(y)|\le96(-\ln\mathcal R_l)$. Splitting the full word into a bounded number of blocks shows $\ln|B_N(y)|\ll K+\ln(pb)$, proving the assertion about $pb$.

## Projected states on a block

Use positions $1,\ldots,N$ in reading order with $v_s=y^{N-s}$. Under the law $\mathbb Q$, digits $\xi_s$ with original independent probabilities $\pi_c=1/4,1/2,1/4$ at $c=-1,0,1$ are conditioned on $X_N=0$, where $X_s=\sum_{u\le s}v_u\xi_u$ in the field. The [omitted law and weights](a-square-root-bound-for-the-loss-of-all-matches.md#statement) are

~~~math
  \mu_i=\mathcal L_{\mathbb Q}(X_i/v_i\mid \xi_i=0),\quad
  w_i=\frac{\mathbb Q(\xi_i=0)}{\sum_s\mathbb Q(\xi_s=0)},\qquad
  D_i=\tfrac12\sum_x|\mu_i(x+1)-\mu_i(x)| .
~~~

Then $D=\sum w_iD_i$, and $J(m)$ is the weighted mean of the mass in common between $\mu_i$ and its translate by an independent signed reading of length $m$. Write $g_s^+,g_s^-$ for the conditional means of $\xi_s$ given the past and the future respectively, and $h_s^+,h_s^-$ for the expected conditional relative entropies against $\pi$.

Fix $`0<\delta<1/4`$. Take the [slow diagonal choice following (5)](the-entropy-and-the-first-two-differences-at-ordinary-cuts.md#inputs-and-the-estimate-with-changes-in-dimension) under (2), using the same threshold in both orders. Primes on projections indicate reversal of the list. Put

~~~math
 \begin{aligned}
     U_s&=P_s(\xi_1,\ldots,\xi_s),&
     W_s&=P'_{N-s}(\xi_N,\ldots,\xi_{s+1}),
     \\ a_s&=P_s\mathbf e_s,&
     b_s&=P'_{N+1-s}\mathbf e_{N+1-s},
     \\ u_s^-&=a_s^* U_s,& u_s^+&=b_s^*W_{s-1},\qquad
     \lambda_s^2=\|a_s\|^2+\|b_s\|^2 .
 \end{aligned}
~~~

Here $\mathbf e_s$ is an endpoint vector and star denotes transpose. Define information terms under $\mathbb Q$ by

~~~math
    I_s^-=\mathsf I(\xi_s;U_s\mid X_s),\qquad
    I_s^+=\mathsf I(\xi_s;W_{s-1}\mid X_{s-1}).
~~~

We list the precise inputs on $I=[\delta N,(1-\delta)N]\cap\mathbb Z$. They follow from (3)–(5) in the cited proof and its [shift test (13)](the-entropy-and-the-first-two-differences-at-ordinary-cuts.md#bounding-the-variances-and-testing-the-shift). For each sign,

~~~math
 \begin{aligned}
   &\lambda_s\ll_\delta D,\qquad
     \sum_{s\in I} h_s^\pm\ll_\delta K,\qquad
     \sum_{s\in I}(\lambda_s/\sqrt\pi-D_s)_+=o_\delta(ND),
   \\ &\sum_{s\in I}\left(h_s^\pm-\mathbb E_{\mathbb Q}[(g_s^\pm)^2]
                +\mathbb E_{\mathbb Q}[(g_s^\pm-u_s^\pm)^2]+I_s^\pm\right)
                  =o_\delta(K).
 \end{aligned} \tag{3}
~~~

The information bound uses $k_{\lfloor\delta N/2\rfloor}\ll_\delta K$ and the decreasing coefficient in the projected entropy estimate. The threshold can increase slowly enough that (2) holds at $\delta/2$ along this choice. Indeed at each stage of the diagonal argument this is just one more fixed-width fraction at a fixed threshold. We also use $`\mathbb E_{\mathbb Q}\exp(t^*\xi)\le\exp(\|t\|^2/2)`$ for every deterministic vector $t$. It applies to $(U_s,W_s)$ as well, since the two projections use disjoint sets of digits.

Use endpoints $\delta N+m\le i\le(1-\delta)N$, with block $`i-m<s\le i`$. Retain those for which the codimension stays constant along this block in both orders, meaning $k_{s-1}=k_s$ and $k_{N-s}=k_{N+1-s}$ at every step. The dimensions in the reversed order agree by scaling and reversing the list of weights. On this range each codimension sequence decreases weakly with width. Thus (2) excludes at most $`2m\,o_\delta(K)=o_\delta(N)`$ endpoints. The retained set is invariant under $i\mapsto N-i+m$. Below we average uniformly on the retained set. All little-oh terms until the last limit allow dependence on $\delta$.

Write $`\mathcal V_s=\mathop{\mathrm{im}}P_s`$ and likewise in reverse. Let $Q_s$ append zero and project from $\mathcal V_{s-1}$ to $\mathcal V_s$. Let $R_s$ do the same from $`\mathcal V'_{N-s}`$ to $`\mathcal V'_{N+1-s}`$. By padding inclusion of minimizing lattices,

~~~math
 \begin{gathered}
    U_s=Q_s U_{s-1}+a_s\xi_s,\qquad
    W_{s-1}=R_s W_s+b_s\xi_s,
    \\ Q_s Q_s^*=I-a_sa_s^*,\qquad R_s R_s^*=I-b_sb_s^*.               \tag{4}
 \end{gathered}
~~~

Indeed the images of the earlier lattice span are killed by the new projection, so the outer products from the old coordinates and the new column sum to the identity on the new image. Both maps are square in orthonormal coordinates and invertible for small $D$. Products of these maps or their inverses on the block have norm $O_\delta(1)$, since $\sum_{\rm block}\lambda_s^2\ll_\delta mD^2\ll_\delta1$.

Write $z_s=(X_s,U_s,W_s)$ for the enlarged state and $\nu_s$ for its probability mass under $\mathbb Q$. For any list of digits on the block each endpoint determines the other by an affine bijection on the field times the two real spaces. We use counting sums with finite support on these spaces.

## The two directions of the path comparison

Consider the true joint law of the initial enlarged state and block digits. Given the history up to a forward step $s$, the conditional digit law is the law given $(X_{s-1},W_{s-1})$. Indeed the past and remaining digits under $\mathbb Q$ are independent conditional on $X_{s-1}$. The variable $U_{s-1}$ uses only the past, $W_{s-1}$ uses only the remainder, and earlier states in the history are recovered from the current state and earlier block digits. In reverse time the same reasoning uses $(X_s,U_s)$. In particular the expected relative entropy against $\pi$ of the enlarged forward conditional law is $h_s^++I_s^+$ by the chain rule, and in reverse it is $h_s^-+I_s^-$.

For the forward auxiliary transition put $`\gamma=\|b_s\|^2`$ and let $r$ be $`b_s^*W_{s-1}`$ clipped to $[-1/4,1/4]$. Use the probabilities proportional to

~~~math
          \pi_c\exp\left(-\frac{r^2-2cr+\gamma c^2}{1-\gamma}\right).
                                                                         \tag{5}
~~~

Use $a_s,U_s$ in reverse. These kernels are defined at arbitrary enlarged states. Without clipping the exponent equals $`\|W_{s-1}\|^2-\|W_s\|^2`$ by (4), with $`\|U_s\|^2-\|U_{s-1}\|^2`$ in reverse. The log normalizer is $-\gamma/2+O(r^4+\gamma^2)$ by Taylor expansion, since the terms of order $r^2$ cancel and the expression is even in $r$.

The sum of expected relative entropies **from the true conditional laws to (5)** over the retained steps, counted once per site, is $o_\delta(K)$ in either direction. To see this in forward time put $g=g_s^+$ and $u=u_s^+$. The fourth moment of $u$ is $O_\delta(D^4)$ by the exponential moment bound, so $\mathbb E(r-u)^2\ll_\delta D^4$. If $\widehat g$ is the enlarged conditional mean, Pinsker gives $\mathbb E(\widehat g-g)^2\le2 I_s^+$. Hence $\mathbb E[\xi_s r]=\mathbb E[g r]+O_\delta(D\sqrt{I_s^+})$. Also $|\mathbb E\xi_s^2-1/2|\ll\sqrt{h_s^+}$. Substituting (5) and its normalizer, the mean divergence at the step is at most

~~~math
 h_s^+-\mathbb E g^2+\mathbb E(r-g)^2+I_s^+
       +O_\delta\left(D\sqrt{I_s^+}+D^2\sqrt{h_s^+}+D^3\right).
~~~

Summation uses (3) and Cauchy–Schwarz. The same proof applies in reverse.

For a block list $c$ write $\pi(c)$ for its original product probability. Let $R_f,R_b$ be the products of the auxiliary probabilities divided by $\pi(c)$, started respectively at the initial state $z$ and the terminal state $x$ of the path. Abbreviate $\nu_{\rm in}=\nu_{i-m}$, $\nu_{\rm out}=\nu_i$ within this block. Then

~~~math
    \mathbb E_i\sum_{x,c}\pi(c)
          |\nu_{\rm in}(z) R_f(z,c)-\nu_{\rm out}(x) R_b(x,c)|=o(1).                    \tag{6}
~~~

In fact both path laws start in their own direction with the true endpoint marginal. The true law on paths has mean relative entropy $o(1)$ to each by the chain rule, since each site occurs in at most $m$ blocks and $mK/N=O(1)$. Use Pinsker, the triangle inequality and the endpoint bijection. This argument compares path measures even on points absent from the true support.

## Translating two paths with the same initial state

At each retained endpoint couple two lists $c^-,c^+$ with each marginal $\pi^{\otimes m}$, independently of the state. In this section all assertions allow arbitrary such couplings. Given a common initial state, their terminal states differ by a displacement $d=(d_{\rm field},t)$ independent of that state. With $t$ in the two real spaces,

~~~math
 \begin{aligned}
   d_{\rm field}&=\sum_s v_s(c_s^+-c_s^-),\qquad
   t=\sum_s d_s(c_s^+-c_s^-),
   \\ d_s&=\left(Q_i\cdots Q_{s+1}a_s,
                   \ -R_i^{-1}\cdots R_s^{-1} b_s\right).
 \end{aligned}                                                       \tag{7}
~~~

All sums here are over the block. In particular $`\|d_s\|\ll_\delta D`$ and $`\sum_s\|d_s\|^2\ll_\delta1`$. For an enlarged endpoint $x$ write $X$ without a subscript for its pair of real components $(U_i,W_i)$. The subscripted $X_i$ still denotes the field coordinate.

For any fixed $C$ we claim

~~~math
  \mathbb E_{i,c^-,c^+}\mathbf1_{\{\|t\|\le C\}}
    \sum_x\left|\nu_{\rm out}(x+d)-e^{-2X^*t-\|t\|^2}\nu_{\rm out}(x)\right|=o(1).         \tag{8}
~~~

We give the truncation details. First sample the lists and draw $x$ independently from $\nu_{\rm out}$, or draw $x+d$ independently from $\nu_{\rm out}$. In either experiment both paths can be run back to the common initial state. Every real state along either path is a sum of linear images of the sampled real endpoint and the two lists, with operator norms $O_\delta(1)$. For the lists this follows since each column is $O_\delta(D)$ and $mD^2=O(1)$. These states therefore have uniformly subgaussian linear forms, by the exponential moment bound, the independent digits in each marginal and Hölder. The unclipped scores in both orientations have fourth moments $O_\delta(D^4)$, so with probability tending to one there is no clipping and the total error from all log normalizers is $o(1)$ in probability.

For either path the changes of the squared norms of both real components between the endpoints are bounded in probability. In detail, relative to the independently sampled endpoint, the corresponding initial component has form $BY+Z$, where $Y$ is that sampled component, $B$ a product of the contractions in (4) or a product of inverses, and $Z$ a function of the lists with bounded second moment. Indeed its coefficient matrices have bounded squared Hilbert–Schmidt norm and each list separately has independent centered digits. For the terminal component use $B=I$ and include any translation in $Z$. The sum of the absolute eigenvalues of $`B^*B-I`$ is $O_\delta(1)$ by telescoping the rank-one defects in (4) and using the bounded product norms. Thus $`Y^*(B^*B-I)Y`$ has bounded first absolute moment. The cross term does too by conditioning on the lists and using independence and the linear moment bound. This proves the required tightness.

With superscripts for the two paths, all four $\ln R_f^\pm,\ln R_b^\pm$ are consequently bounded in probability. The differences of the forward and backward logarithms have the form

~~~math
 \ln(R_f^\pm/R_b^\pm)=
       \|(U_{i-m},W_{i-m})\|^2-\|X^\pm\|^2
       +\tfrac12\sum_s(\|b_s\|^2-\|a_s\|^2)+o_{\Pr}(1),
       \qquad X^-=X,\quad X^+=X+t .
~~~

The deterministic sum cancels when the paths are compared. Restrict first to logarithms bounded in magnitude by a fixed $L$ and errors in this formula at most $\varepsilon$. On this set replacing $\nu_{\rm out}(x+d)$ by $\nu_{\rm out}(x)$ times the ratio of the two forward-to-backward ratios costs at most $O_L(1)$ times the sum of the two absolute path errors in (6), by comparing both to the common $\nu_{\rm in}(z)$. The integrated cost is $o_L(1)$ since each list has the prescribed marginal and translation of the summation variable by $d$ is bijective. Replacing the ratio by $`\exp(-2X^*t-\|t\|^2)`$ then costs $O_L(\varepsilon)$ in mean. On the complement, the $\nu_{\rm out}(x+d)$ mass is controlled by the second sampling experiment. The weighted $\nu_{\rm out}(x)$ mass is controlled by the first and Cauchy–Schwarz, since on $`\|t\|\le C`$ the exponential has bounded second moment conditional on the lists. Take the sequence limit, then $\varepsilon\downarrow0$ and $L\to\infty$ to get (8).

## A Gaussian identity from independent thinning

For each position in the block use three independent fair bits $B_s,A_s,E_s$, independently across sites. Set $c_s^-=B_s-A_s$, $c_s^+=E_s-A_s$ and use (7) for $d,t$. Draw the endpoint $x$ from $\nu_{\rm out}$ independently of the bits conditional on the cut. Define

~~~math
                    Y=X^*t,\qquad T=\|t\|^2 .
~~~

The pair $(Y,T)$ is tight since $\mathbb E T\ll_\delta1$ and $\mathbb E(Y^2\mid i,t)\le T$. We show that in every subsequential limit the conditional law of $Y$ given $T$ is normal of mean zero and variance $T/2$, including a point mass at zero for $T=0$.

Fix $`0<\rho<1`$. Independently retain each difference $E_s-B_s$ with probability $\rho$ and put a zero otherwise, obtaining $d',t'$ in place of $d,t$. This new displacement is still given by two lists of the prescribed marginal laws. Just replace $E_s$ by $B_s$ at the discarded sites in the second list. Interchanging the lists also realizes $-d'$. We have

~~~math
 \begin{aligned}
  \mathbb E(t'\mid i,\text{original bits})&=\rho t,
  \\ \mathbb E\|t'\|^2&\ll_\delta\rho,\qquad
  \mathbb E\|t'\|^4\ll_\delta \rho^2+\rho D^2 .
 \end{aligned}
~~~

The last estimate follows by expanding the fourth moment. Only repeated pairs and single sites of multiplicity four survive, with bounds proportional to $`\rho^2(\sum_s\|d_s\|^2)^2`$ and $`\rho\sum_s\|d_s\|^4`$ respectively.

Let $g$ be continuous with compact support in $[0,\infty)$, and let $\psi$ be bounded and smooth with bounded first three derivatives. Test (8) for the displacement $-d'$ against $`g(T)\psi(X^*t)`$ with $`\|t'\|\le1`$. The test may use all the bits because (8) controls the mean absolute error. Translating the summation variable gives

~~~math
 \mathbb E\left[\mathbf1_{\{\|t'\|\le1\}} g(T)
  \left(\psi(Y+t^*t')-\psi(Y)e^{2X^*t'-\|t'\|^2}\right)\right]=o(1).
~~~

Subtract the formula with $t'$ negated and divide by two. The linear terms inside the parentheses are $`(t^*t')\psi'(Y)-2(X^*t')\psi(Y)`$. The mean error is $`O_{\delta,g,\psi}(\mathbb E\|t'\|^3)`$, since $`\|t\|`$ is bounded on the test support and, conditional on the lists, $`X^*t'/\|t'\|`$ is uniformly subgaussian when $t'\ne0$. This same error bound permits removing the cutoff in the linear terms. Take the conditional expectation over retention and divide by $\rho$. The error is $O_{\delta,g,\psi}(\sqrt\rho+D)+o_\rho(1)$ by Cauchy–Schwarz. Passing first to any joint weak limit and then taking $\rho\downarrow0$ gives

~~~math
        \mathbb E\big[g(T)\big(T\psi'(Y)-2Y\psi(Y)\big)\big]=0.
~~~

The bounded second moment of $Y$ justifies the linear term in the limit. Taking exponential tests at rational frequencies and using continuity, the conditional characteristic function satisfies $\varphi'(u)=-uT\varphi(u)/2$ almost surely. This proves the conditional normal law.

### From the enlarged state to the original coefficients

The mean enlarged overlap for these lists equals

~~~math
 \mathbb E\min(1,e^{-2Y-T})+o(1)=\mathbb E G(T/2)+o(1).              \tag{9}
~~~

The first identity uses (8), the Lipschitz bound for the minimum and then the tightness of $T$ to remove the cutoff, since both overlap expressions are bounded by one. The second follows on every weakly convergent subsequence by completing the square for the conditional normal law.

Dropping the real components can only increase the overlap under a fixed displacement. Dividing the field coordinate by $v_i$ gives displacement $\sum_{s=i-m+1}^i y^{i-s}(E_s-B_s)$, precisely the signed reading in $J(m)$. The field state at $i$ includes digit $i$. When that digit is forced to zero, $X_i/v_i$ is the prefix reading times $y$ and the remaining suffix must give $-y^{N-i}X_i/v_i$ in its own base. Thus the omitted count in the integer definition is $F_{i-1}$. Conditioning this state on $\xi_i=0$ changes its law in total variation by $O(\sqrt{h_i^-})$, since its density is the reverse conditional zero probability divided by the unconditional one under $\mathbb Q$, which is at least $1/2$. Use Pinsker and the fact that the reverse law depends on the future through $X_i$. By (3) this costs $o_\delta(1)$ in the averaged overlap. The weights $w_i$ satisfy $w_i\ge(1-o(1))/N$ uniformly, because $\mathbb Q(\xi_i=0)\ge1/2$ and $\sum_i h_i^-\ll ND$ imply the mean zero probability is $1/2+o(1)$.

At a retained cut let $C_i$ be the matrix of columns $d_s$ in (7) and put $`K_i=C_i^*C_i`$. In (9) replace the independent differences $E_s-B_s$ by independent normals of variance $1/2$. The cost is $o_\delta(1)$ uniformly. Indeed smooth $`2\Phi(-\|t\|/\sqrt2)`$ by replacing $`\|t\|`$ with $`\sqrt{\|t\|^2+\epsilon^2}`$. This costs $O(\epsilon)$ and the third directional derivatives on unit vectors are $O(\epsilon^{-2})$ for $`0<\epsilon<1`$. Taylor replacement one site at a time costs $`O(\epsilon^{-2}\sum_s\|d_s\|^3)=O_\delta(\epsilon^{-2}D)`$. Let $\epsilon$ decrease after taking the sequence limit.

For a standard Gaussian vector $Z$ define

~~~math
 \mathcal J_i=\mathbb E G(Z^*K_i Z/4)
        =\frac2\pi\int_0^{\pi/2}
                \det(I+K_i/(4\sin^2\theta))^{-1/2}\,d\theta .
~~~

This is the [Gaussian integral (7)](the-low-degree-lift-for-a-long-binomial-comparison.md#reading-the-scale-back-from-the-profile). We have proved

~~~math
                    J(m)\ge \frac1N\sum_{i\ {\rm retained}}\mathcal J_i
                              -o_\delta(1).                            \tag{10}
~~~

## Reflection of the two spectra

Put $Q=Q_i\cdots Q_{i-m+1}$ and $R=R_{i-m+1}\cdots R_i$. Denote the negative logarithms of the singular values of $R,Q$ by $r_j,s_j$ respectively, allowing different list lengths. They are nonnegative. By (4) and (7) the two row blocks of $C_i$ have products with their transposes

~~~math
                    I-QQ^*,\qquad R^{-1}(R^{-1})^*-I .
~~~

Indeed the first sum telescopes the defects $`a_sa_s^*`$, and the second telescopes $`R_s^{-1}b_sb_s^*(R_s^{-1})^*=R_s^{-1}(R_s^{-1})^*-I`$. Thus $K_i$ is a sum of positive semidefinite matrices with eigenvalues $1-e^{-2s_j}$ and $e^{2r_j}-1$, ignoring additional zeros. Set

~~~math
 v(i)=\tfrac12\left(\sum_j r_j+\sum_j s_j\right)
     =-\tfrac14\sum_{s=i-m+1}^i
          \big(\ln(1-\|a_s\|^2)+\ln(1-\|b_s\|^2)\big).               \tag{11}
~~~

At the reflected cut $i'=N-i+m$ the two lists interchange. We justify the symmetry of projections needed here. At every pair of consecutive widths $j-1,j$ used on such a block with equal codimensions, the minimizing span at $j-1$ consists of the fitting multiples of an integer polynomial $P$, by the [consecutive shifts argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). Both endpoints map onto $\mathbb Z$ by the [endpoint argument](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#projecting-the-prefixes), since $j-1$ is at least a fixed positive fraction of $N$. Taking the primitive generator gives a monic $P$ with constant term $\pm1$ by Gauss's lemma. At width $j$ the span is the fitting multiples of the same $P$ by inclusion of the two translates and dimension.

At width $j-1$, project the last coordinate vector onto the minimizing span and divide by its last coordinate. This gives a multiple of $P$ with an endpoint coefficient one and norm $`(1-\|P_{j-1}\mathbf e_{j-1}\|^2)^{-1/2}`$. The logarithmic Mahler measure of $P$ is therefore $O_\delta(D^2)$ by Jensen and Parseval, using the unit endpoints. Every irreducible factor is reciprocal up to sign for small $D$, by the [small measure argument](asymmetric-widths-for-a-signed-ratio.md#the-entire-original-prime-width) or by cyclotomicity. Thus both spans are invariant under reversal of coordinates. At any width the reversed kernel is the reflection of the ordinary one by scaling the weights, and reflection carries the greatest-rank minimizer to the other by uniqueness. It follows at these widths that $`P'_j=P_j`$ and $`P'_{j-1}=P_{j-1}`$ in their respective list orders. Consequently $R_s$ agrees with $Q_{N+1-s}$ in the corresponding coordinates. The two products swap at $i'$, as claimed. In particular $v(i')=v(i)$.

## A common tangent at small argument

Let $z_0=\sqrt{mh}$ and $L_0(z)$ be the tangent at $z_0$ to $g_0(z)=G(z^2)$ on $z\ge0$. This function is convex, with $`g_0'(z)=-\sqrt{2/\pi}\,e^{-z^2/2}`$. We show at each reflected pair that

~~~math
     \tfrac12(\mathcal J_i+\mathcal J_{i'})
                         \ge L_0\big(\sqrt{v(i)}\big).                \tag{12}
~~~

The local argument $v=v(i)$ can be large even when $mh$ is small.

For $t=1/(4\sin^2\theta)$ and $x\ge0$ define

~~~math
 \begin{aligned}
     q_t(x)&=(1+t(e^{2x}-1))(1+t(1-e^{-2x})),
     \\ d_t(z)&=\tfrac14\ln q_t(2z)-2tz .
 \end{aligned}
~~~

For positive semidefinite $B,C$ we have $\det(I+B+C)\le\det(I+B)\det(I+C)$ by factoring out the first determinant and using $(I+B)^{-1}\le I$. Apply this at the two cuts and take the geometric mean as a lower bound on the arithmetic mean of their integrands. The resulting geometric mean is at least $\prod_x q_t(x)^{-1/4}$, using both lists $r_j,s_j$ with multiplicity.

We have $d_t(0)=0$ and $d_t'(z)\le0$ if $t\ge1/2$ or $z\le1/8$. Indeed the derivative condition is

~~~math
       q_t(2z)-\cosh(4z)-t\sinh(4z)
             =(4t^2-2)\sinh^2(2z)+t\sinh(4z)\ge0 .
~~~

Use $t\ge1/4$ and $\tanh(2z)\le1/4$ in the small range. When $1/4\le t\le1/2$ we also have $d_t'(z)\le1/2$ and $d_t''(z)\le1$. For the first use

~~~math
   d_t'(z)+2t=\frac{t(1+t)e^{4z}+t(1-t)e^{-4z}}{q_t(2z)}\le1,
~~~

since $1-2t^2\ge2t(1-t)e^{-4z}$. For the second differentiate the two log factors separately. The first contributes $4t(1-t)e^{4z}/(1-t+te^{4z})^2\le1$ and the second contributes a nonpositive quantity. Integrating $\min(1/2,z-1/8)$ above $1/8$ gives $d_t(z)\le z^2/3$. Indeed the integral is $(z-1/8)^2/2$ through $5/8$ and $z/2-3/16$ thereafter.

Since the sum of $x/2$ over both lists is $v$, the paired integrand is at least $e^{-2tv}$ if $v\le1/8$ or $t\ge1/2$. In the remaining range it is at least $e^{-2tv-v^2/3}$. The region $`t<1/2`$ occupies half the integration interval. Thus

~~~math
   \tfrac12(\mathcal J_i+\mathcal J_{i'})\ge
   \begin{cases}
      G(v) & v\le1/8,
      \\ G(v)-v^2e^{-v/2}/6 & v>1/8 .
   \end{cases}                                                       \tag{13}
~~~

The first case implies (12) by convexity. Write $A=\sqrt{2/\pi}$, so $L_0(z)\le1-Ae^{-z_0^2/2}z$. For $v\ge2$ this upper bound at $\sqrt v$ is negative since $z_0^2\le10^{-3}$. For $1/8\le v\le2$ integrate $1-e^{-u^2/2}$ from zero to $\sqrt v$. Using

~~~math
 e^{v/2}(1-e^{-u^2/2})=\int_0^{u^2/2}e^{v/2-r}\,dr
      \ge\int_0^{u^2/2}\left(1+(v/2-r)+(v/2-r)^2/2\right)dr
~~~

gives

~~~math
 G(v)-v^2e^{-v/2}/6-(1-A\sqrt v)
   \ge\frac{v^{3/2}e^{-v/2}}6
                \left(A(1+0.35v+0.06v^2)-\sqrt v\right).
~~~

The bracket is greater than $0.08$ by $v^2\ge2v-1$ and minimizing $A(0.94+0.47v)-\sqrt v$, whose minimum is $0.94A-1/(1.88A)$. Since $0.08e^{-1}/48>A(1-e^{-10^{-3}/2})$, this proves (12) throughout.

## Averaging the tangent

On retained cuts, $v(i)=\tfrac14\sum_{s=i-m+1}^i\lambda_s^2+O_\delta(mD^4)$ by (11). The two terms in $\lambda_s^2$ are monotone in opposite directions by padding, and each is $O_\delta(D^2)$ throughout $I$. Thus

~~~math
       \frac1N\sum_{i\ {\rm retained}} |v(i)-m\lambda_i^2/4|
            \ll_\delta mD^4+m^2D^2/N=o(1).
~~~

Indeed for a fixed lag $`a<m`$ the sum of absolute changes of either monotone sequence is $O_\delta(a D^2)$ by telescoping. Taking square roots costs $o(1)$ in the average by Cauchy–Schwarz. Using (3) and the lower bound on $w_i$ gives

~~~math
      \frac1N\sum_{i\ {\rm retained}}\sqrt{v(i)}
         \le\frac{\sqrt{\pi m}}{2N}\sum_i D_i+o(1)
         \le\sqrt{mh}+o(1).
~~~

In (10) pair the retained cuts by reflection and apply (12). The tangent is decreasing and affine, so assigning argument zero at discarded cuts gives a mean tangent value at least $G(mh)-o(1)$. Removing these extra terms costs at most $2\delta+o_\delta(1)$ since $L_0(0)\le1$. Letting $\delta\downarrow0$ proves (1).

## What near equality forces at individual cuts

Suppose (2) holds, $m\to\infty$, and $`J(m)+1000mD^2=q_*+o(1)`$. Then

~~~math
   mh\to v_*,\qquad
   \frac1N\sum_{i=1}^N\left|\frac{D_i}{D}-1\right|\to0 ,
~~~

where $`v_*`$ is the unique minimizer defining $`q_*`$. In the same regime the two lists of singular logarithms over $m$ steps satisfy $\sum_j(r_j^2+s_j^2)\to0$ in probability for a uniform retained cut, with a sufficiently slow diagonal choice of $\delta\downarrow0$.

Indeed (1) and strict convexity of $G(v)+(4000/\pi)v$ give $`mh\to v_*>0`$. Use the preceding estimates along a diagonal on which the discarded proportion and all averaged errors tend to zero. This is possible by first taking a sequence of fixed $\delta$ decreasing to zero. By (10) and the tangent calculation the mean nonnegative gap in (12) tends to zero. For $v\le1/8$ the gap dominates that of the strictly convex $g_0$ from its tangent at $z_0$ evaluated at $\sqrt v$. For $v\ge1/8$ the proof of (12) gives a uniform positive gap, using the strict numerical inequality up to $2$ and the negative tangent thereafter. Consequently $`v(i)\to v_*`$ in probability on the retained set.

Moreover on $v\le1/8$ the bound by $G(v)$ in (13) gains at least $c\sum_j(r_j^2+s_j^2)$ for some absolute $c>0$. On the angular range $1\le t\le2$ of positive measure, the derivative comparison gives $d_t'(z)\le-c_1z$ for $0\le z\le1/8$, since $t\sinh(4z)\ge4z$ and $q_t(2z)$ is bounded there. Integrate this inequality and keep the resulting gain in the paired exponential integrand, whose comparison value $e^{-2tv}$ is bounded below on this range. This proves the assertion about the lists.

Finally the averaged approximation in the preceding section gives $`\sqrt m\,\lambda_i/2\to\sqrt{v_*}`$ in probability. Thus $\lambda_i/(\sqrt\pi D)\to1$ on typical retained cuts. By (3) the mean of $(1-D_i/D)_+$ over all cuts tends to zero, since this variable is bounded by one and tends to zero in probability. The unweighted mean of $D_i/D$ is at most $1+o(1)$ by the lower bound on $w_i$. This proves the claimed first norm convergence.
