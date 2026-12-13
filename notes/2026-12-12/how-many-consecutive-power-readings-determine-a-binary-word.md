# How many consecutive power readings determine a binary word

Take a single word $F(T)=\sum_{i=0}^{n-1}e_iT^i$, with $`e_i\in\{0,1\}`$. Given its width, observe $F(x),F(x^2),\ldots,F(x^t)$. For a Salem number $\lambda$ put $H=\log\lambda$. The readings determine the entire word at **every** width if

```math
                  H\left\lfloor\frac{(t+1)^2}{4}\right\rfloor\ge\log2 .
                  \tag{1}
```

Conversely, if $Ht(t+1)/2<\log2$, collisions occur at every sufficiently large width. Thus if Salem numbers approach one, the number of consecutive readings needed for exact recovery grows on the scale $H^{-1/2}$. At Lehmer's degree-ten Salem number the exact answer is three. With two readings the first collision occurs at width 24. Both conclusions about this example hold in a prime cycle throughout the range specified below.

Previous work obtained near-full joint entropy from the measures of the distinct powers. The argument here recovers every bit using a linear functional and gives an explicit criterion for the Salem gap in terms of exact injectivity at prime reductions. Common zeros of signed power series at several contractions also arise in the study of self-affine sets. [Earlier entropy bound](../../solved-conjectures/research/lehmer-mahler-measure/recovering-one-binary-word-from-the-first-powers-of-a-connected-multiplier.md) · [Shmerkin and Solomyak](https://arxiv.org/abs/math/0504545)

## A finite matrix gives an all-length decoder

The sufficient bound works for any complex $x$ with $|x|>1$ on replacing $H$ by $\log|x|$. Set $q=1/x$. Reversing the known-width word turns the readings at $x^j$ into readings at $q^j$, since $F^{\rm rev}(q^j)=q^{j(n-1)}F(x^j)$.

Let $B$ be a nonempty finite set of nonnegative integers and $k\ge1$. Suppose the observed exponents include $k+B+B$. Set $W=k|B|+2\sum_{a\in B}a$. For $A(z)=\sum_{a\in B}v_a z^a$ minimize

```math
          \sum_{i\ge0}|q|^{ki}|A(q^i)|^2
          \qquad\text{subject to } A(1)=1 .
```

The Hermitian Gram matrix is $`G_{ab}=(1-|q|^k\overline q^{\,a}q^b)^{-1}`$ and it is positive definite by the Vandermonde determinant on the distinct $q^a$. Removing the term $i=0$ subtracts $`\mathbf1\mathbf1^*`$ from $G$. The resulting matrix equals $`|q|^kD^*GD`$ with $D_{aa}=q^a$. Taking determinants gives

```math
      1-\mathbf1^*G^{-1}\mathbf1=|q|^W,\qquad
      \min_{A(1)=1}\sum_{i\ge0}|q|^{ki}|A(q^i)|^2
                     =\frac1{1-|q|^W}.
```

Choose the minimizing $A$ and set $P(z)=z^k A(z)^2$. The square uses only the available exponents. It has $P(1)=1$ and $\sum_{i\ge1}|P(q^i)|=|q|^W/(1-|q|^W)$. Hence if $|q|^W\le1/2$, the absolute tail over any finite word is strictly less than one. Strictness at equality follows since a nonzero polynomial cannot vanish at all remaining $q^i$.

To read a digit, replace the current digits by signs $s_i=2e_i-1$. The known width and the measured coordinates give $\sum_i s_iP(q^i)$ by linear combination. Its real part has the sign of $s_0$. Subtract the recovered digit in every coordinate and divide the residual by $q^j$ there. This recovers the next digit with the same functional. For observations $1,\ldots,t$ choose $`B=\{0,\ldots,l-1\}`$ and $k=t-2l+2\ge1$. The best $W=l(t-l+1)$ is $\lfloor(t+1)^2/4\rfloor$, proving (1).

For the converse fix a Salem number and $t$, then let $n$ grow. In the Minkowski embedding of $\mathbb Z[\lambda]$, the expanding real coordinate of $F(\lambda^j)$ has absolute value at most $n\lambda^{j(n-1)}$, and each remaining coordinate has absolute value at most $n$. Lattice point counting in this box gives at most $\exp(njH+O_{\lambda,j}(\log(2n)))$ values. Multiplying over $j$ bounds the joint image by $\exp(nHt(t+1)/2+O_{\lambda,t}(\log(2n)))$. If this is less than $2^n$, some two words agree in every coordinate. This also proves the necessity of $Ht(t+1)/2\ge\log2$ for exact recovery at unbounded widths.

## The sharp threshold for a real linear detector using three readings

For real $0<q<1$ let $V_t(q)$ be the minimum of $\sum_{i\ge1}|P(q^i)|$ over real $P$ of degree at most $t$ with $P(0)=0$ and $P(1)=1$. This is the smallest possible absolute tail for a normalized linear reading of the constant digit. A value at most one gives exact recovery at every finite length. If the value exceeds one, for sufficiently long words no real linear threshold separates the two choices of that digit. Indeed their projected convex hulls are intervals, separated precisely when the finite tail is less than one. The finite minima increase to the infinite minimum by compactness, since the first $t$ evaluations bound all the coefficients on any sublevel set.

This optimization reduces to integer positions. An extreme minimizer has the form

```math
                   P(z)=z^r\prod_{h\in I}\frac{z-q^h}{1-q^h},
                \qquad |I|=t-r,\quad I\subset\mathbb Z_{>0}.
```

Indeed if its order at zero is $r$ and it has fewer grid roots than $t-r$, there is a nonzero degree-at-most-$`t`$ perturbation preserving these roots, divisibility by $z^r$, and the normalization at one. After division by $z^r$ the minimizer has a nonzero limit at zero. Small perturbations of either sign therefore preserve the signs at every other grid site, making the objective affine along this segment. At a minimum both endpoints then minimize, contradicting extremality. Compactness gives an extreme minimizer.

For each of these root patterns its tail is strictly increasing in $q$. Write $[k]_q=1+q+\cdots+q^{k-1}$ and let $`\mu_k=q\,d\log[k]_q/dq`$, the mean index with weights $q^j$. For $i<h$, the factor at $q^i$ in absolute value is $q^i[h-i]_q/[h]_q$. Its logarithmic derivative times $q$ is $i+\mu_{h-i}-\mu_h\ge0$ by conditioning on indices at least $i$. For $i>h$ the corresponding derivative is $h+\mu_{i-h}-\mu_h>0$. The initial factor $q^{ir}$ is strictly increasing. Applying this comparison to an attaining pattern at the larger $q$ proves strict increase of $V_t(q)$.

For $t=3$ take $`I=\{4,12\}`$ and $r=1$. In the sum over $i\ge1$ the negative terms occur only at $5\le i\le11$. Put

```math
 A_j(q)=\frac{q^j-2q^{5j}+2q^{12j}}{1-q^j},\qquad
 T(q)=\frac{A_3-(q^4+q^{12})A_2+q^{16}A_1}{(1-q^4)(1-q^{12})}.
```

Here $T$ is the absolute tail of this particular filter. The unique solution of $`T(q_*)=1`$ lies between $85464443/10^8$ and $85464444/10^8$. To certify optimality there, assign sign $-1$ at $5,\ldots,11$ and $+1$ elsewhere, with two free values $1+u,1+v$ at sites $4,12$. Solve

```math
              A_j(q_*)+u q_*^{4j}+v q_*^{12j}=1,\qquad j=1,2.
```

Both free signs lie strictly between $-1$ and $1$ by rational bounds on the isolating interval. The equation also holds at $j=3$. Indeed combining the three left sides with the coefficients of the filter gives exactly $`T(q_*)=1`$, as the two free sites are roots. The coefficients sum to one and the cubic coefficient is nonzero. Pairing these signs with the values of any normalized cubic now bounds its absolute tail below by one. Thus $`V_3(q_*)=1`$. Monotonicity gives the sharp threshold $`x_*=1/q_*\simeq1.17007724`$ for linear first-digit separation at all finite widths. A failure of linear separation permits nonlinear recovery. [Exact rational certificate](verify_three_power_decoder.py)

## Lehmer's number and its first collision

Take $\lambda=1.176280818\ldots$, with minimal polynomial $L(X)=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$. Since $`\lambda>x_*`$, three readings recover every word. For two readings the following distinct words agree at both $X=\lambda$ and $X=\lambda^2$. [Smyth's Salem-number survey](https://www.maths.ed.ac.uk/~chris/papers/Salem_survey290115.pdf)

```math
             1+X^8+X^9+\cdots+X^{15}+X^{23}
                = X^2+X^3+X^5+X^6+X^{17}+X^{18}+X^{20}+X^{21}.
```

The difference equals $(1+X^3)LL_2$, where $L_2=X^{10}-X^9-X^7+X^6-X^5+X^4-X^3-X+1$ is the minimal polynomial of $\lambda^2$. Indeed $L(-X)L(X)=L_2(X^2)$ and the ten squares of the conjugates are distinct, since the irreducible $L(X)$ and $L(-X)$ are coprime. Any common signed multiple of degree at most 22 would, after removing an initial monomial and normalizing its constant term, have the form $LL_2(1+bX+cX^2)$. The first six coefficients of $LL_2$ are $1,0,-1,-2,0,0$. Its product with the quotient has coefficients $b$ and $-2-b$ at indices one and three, forcing $b=-1$. Its coefficients $2-c$ and $-2c$ at four and five cannot then both be signed digits. This proves minimality. More generally, for every Salem number in $`[x_*,2^{1/3})`$, the box bound and the three-reading decoder give exactly three readings for recovery at every width.

## Exact recovery in the finite cyclic group

Let $x$ be a root of the Salem minimal polynomial modulo $p$, with degree $d$ in characteristic zero. A nonzero signed difference $U(\lambda^j)$ of length $n$ has absolute norm at most $n^d e^{(n-1)jH}$. Reduction at $x$ cannot kill it when this bound is below $p$. Thus the native and modular joint partitions agree through $t$ readings whenever

```math
                    d\log n+(n-1)tH<\log p .
```

This is an injectivity result for the finite residues themselves. The sign decoder uses the native complex values. At Lehmer's fixed number the triple therefore distinguishes all $2^n$ words at every sufficiently large prime admitting a root, simultaneously for all $n$ satisfying the displayed inequality. For instance $n=\lfloor2\log p\rfloor$ qualifies there, even though a single residue has fewer than $2^n$ possible values. The width-24 collision for two readings survives at every such prime. For all sufficiently large primes, the two readings have their first collision at width 24 by applying the same norm bound through width 23.

There is an exact criterion for the Salem gap. A positive lower bound for $\log\lambda$ over Salem numbers is equivalent to existence of a fixed $t$ such that for every fixed Salem number with $0<H<\log2$ and all sufficiently large primes admitting a root $x$, the first $t$ readings determine every binary word of width $m=\lfloor(\log_2p)/2\rfloor$ at $x$. The cutoff prime here may depend on the Salem number. For the forward implication choose $t$ from (1) at the assumed lower bound. At each source one can stop at $j=\min(t,\lceil\log2/H\rceil)$, since the coordinate at the latter exponent alone separates every word. Now $jH<2\log2$, giving the norm transfer at $m$ for all sufficiently large $p$. Conversely, a source with $Ht(t+1)/2<\log2$ has collisions at every sufficiently large native width, hence at every reduction there. Infinitely many rational primes admit such a reduction, for example the completely splitting primes. This gives the quantitative necessary lower bound $H\ge 2\log2/(t(t+1))$ in the tested range. Existence of one uniform $t$ for these small Salem numbers remains open. The full Lehmer problem also includes reciprocal units with several expanding conjugates.
