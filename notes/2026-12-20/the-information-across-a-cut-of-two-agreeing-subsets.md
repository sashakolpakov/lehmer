# The information across a cut of two agreeing subsets

Consider two independent uniform subsets of the first $n$ powers in a prime cycle, conditioned on equal readings. We compare two predictions of one difference digit. Both predictors see the partial sum immediately after that digit. The second also sees the partial sum $k$ steps before it. We obtain an exact formula for the [first return test](the-first-return-of-the-normalized-binary-collision-count.md#the-finite-question) and a necessary condition for slow growth. On a long range of distances the gain from this extra observation must sum to at least a logarithm, with leading coefficient $1/2$. There is a version using rational numbers alone.

## The predictions

Let $p$ be an odd $n$-bit prime and $x$ have order at least $n$ modulo $p$. Under the original law take independent digits $\xi_r$ with law $u$ giving probabilities $1/4,1/2,1/4$ to $-1,0,1$. Write

~~~math
 Z_t=\sum_{0\le r\lt t} x^r\xi_r,\qquad
 C_t=\Pr(Z_t=0),\qquad K_t=-\ln C_t,\qquad s=K_n/n,\qquad
 b=\lfloor(\ln2)/s\rfloor .
~~~

Let $Q$ be the law conditioned on $Z_n=0$. All entropies, information and expectations below refer to $Q$ unless indicated otherwise. The path $Z$ remains Markov. Indeed, given the present position, the condition on the final position only restricts the future of the original walk.

For $0\le k\lt n$ and $k\le r\lt n$ write

~~~math
    P_{r,k}=Q(\xi_r\in\cdot\mid Z_{r-k},Z_{r+1}),\qquad
    P_r=Q(\xi_r\in\cdot\mid Z_{r+1}).
~~~

Measure the gains by

~~~math
 \begin{aligned}
 D_k&=\sum_{r=k}^{n-1}\mathbb E\,D_{\rm KL}(P_{r,k}\Vert P_r),
 \\ W_k&=\sum_{r=k}^{n-1}\mathbb E\sum_{a=-1}^1
                     \frac{(P_{r,k}(a)-P_r(a))^2}{u(a)} .
 \end{aligned}                                                        \tag{1}
~~~

The second statistic is rational. With $\Delta_{r,k} f$ denoting the difference of expectations of $f$ under the two predictions, it is exactly

~~~math
 W_k=\sum_{r=k}^{n-1}\mathbb E\left[
    2(\Delta_{r,k}\xi)^2+4(\Delta_{r,k}\xi^2)^2\right],
~~~

since $`1,\sqrt2\,\xi,2\xi^2-1`$ are an orthonormal basis under $u$.

Both $D_k$ and $W_k$ are nonnegative and nonincreasing in $k$. In fact $P_{r,k+1}$ is the conditional expectation of $P_{r,k}$ given $Z_{r-k-1},Z_{r+1}$, by the Markov property. Use convexity and drop the summand at $r=k$.

## A lower bound over many cuts

Suppose $i\ge1$, $m\ge2$ are integers with $mi\le n$, and that the readings of length $i$ with coefficients from $0$ through $m$ are all different. If $m\le b$, then

~~~math
 \boxed{\begin{aligned}
   \frac1{ni}\sum_{k=i}^{mi-1}D_k
       &\ge \tfrac12\ln m-3,
   \\ \frac1{ni}\sum_{k=i}^{mi-1}W_k
       &\ge \tfrac12\ln m-9.
 \end{aligned}}                                                       \tag{2}
~~~

Thus violation of either bound, given the injectivity and length hypotheses, proves $C_n\lt2^{-n/m}$. The number of distinct ordinary subset sums then exceeds $2^{n/m}$ by Cauchy–Schwarz.

The proof will also give a sufficient condition for the first return at the particular input. We first record the exact equality behind these comparisons.

## Conditioning at every join

For an interval $I=[a,b')$ of positions let $q_I$ be the **original** law of $Z_{b'}-Z_a$ and put

~~~math
   V(I)=\mathbb E\ln\frac{q_I(0)}{q_I(Z_{b'}-Z_a)},\qquad F_j=K_j-js.
~~~

Here $q_I(0)=C_{|I|}$ by scaling. The law is the difference of two independent copies of a binary reading, so its largest atom is at zero by Cauchy–Schwarz. Thus $V(I)\ge0$.

At a join, the conditional distribution of the two child displacements given their sum is unchanged by conditioning on $Z_n=0$, since the remaining digits are independent of both children under the original law. In particular, if $I$ is divided into consecutive intervals $L,R$ and $\nu_I$ denotes the law of its displacement under $Q$, then

~~~math
 D_{\rm KL}(\nu_I\Vert q_I)
   =D_{\rm KL}(\nu_L\Vert q_L)+D_{\rm KL}(\nu_R\Vert q_R)
                   +\mathsf I_Q(Z(L);Z(R)),
~~~

where $Z(L),Z(R)$ denote the displacements. This follows by computing the divergence of their joint law from $q_L\otimes q_R$ in two ways. Iterating on any binary tree of consecutive joins decomposes $K_n$ into the leaf divergences and all the mutual informations at joins.

For any partition into consecutive intervals the probability under $Q$ of the path at the partition cuts is the product of $q_I$ at its displacements divided by $C_n$. Computing the entropy of this path by the Markov property gives

~~~math
 \sum_{I=[a,b')}\! F_{|I|}
       =\sum_{I=[a,b')}\big(\mathsf H_Q(Z_{b'}\mid Z_a)-V(I)\big).     \tag{3}
~~~

Use all $j$ partitions obtained by taking interior cuts in one residue class modulo $j$, with endpoints $0,n$ in every partition. Define

~~~math
 \begin{aligned}
 A_j&=(n-j+1)F_j+2\sum_{a=1}^{j-1} F_a,

 \\ M_j&=\sum_{t=0}^{n-j}\mathsf I_Q(Z_t;Z_{t+j}),
 \\ V_j&=\sum_{t=0}^{n-j} V([t,t+j))
        +\sum_{a=1}^{j-1}\big(V([0,a))+V([n-a,n))\big).
 \end{aligned}
~~~

Every interval of length $j$ appears once, as does each shorter interval abutting either end. Every interior cut occurs once. Hence

~~~math
        A_j=\sum_{t=1}^{n-1}\mathsf H_Q(Z_t)-M_j-V_j .
~~~

Moreover $M_j$ is decreasing and convex in $j$. Indeed, for $1\le j\lt n$, subtract successive sums and use that the terminal position is constant. By the Markov property,

~~~math
 M_j-M_{j+1}
   =\sum_{t=0}^{n-j-1}\mathsf I_Q(Z_t;Z_{t+j}\mid Z_{t+j+1})
   =D_j .
~~~

Given $Z_{t+j+1}$, the position $Z_{t+j}$ and the digit $\xi_{t+j}$ determine each other since the three possible increments are distinct. This gives the second equality, and monotonicity of $D_j$ gives convexity. We have proved the identity

~~~math
       \boxed{\displaystyle
         A_j-A_i=\sum_{k=i}^{j-1}D_k-(V_j-V_i)
                             \qquad(1\le i\lt j\le n).}              \tag{4}
~~~

In particular, some $i\lt a\le j$ has $F_a\le F_i$ whenever

~~~math
                  V_j-V_i\ge\sum_{k=i}^{j-1}D_k-(j-i)F_i .           \tag{5}
~~~

Indeed, subtracting $(j-i)F_i$ from $A_j-A_i$ gives

~~~math
     (n-j+1)(F_j-F_i)+2\sum_{a=i+1}^{j-1}(F_a-F_i).
~~~

Under (5) this is nonpositive. This argument uses no injectivity hypothesis. For an injective binary prefix $i$, $A_i=nF_i$, so (4) also gives the simple sufficient condition $\sum_{t=1}^{n-1}\mathsf H_Q(Z_t)\le(n+j-i)F_i$ by nonnegativity of $M_j,V_j$.

## Counting with the same block in several positions

Assume the hypotheses of (2). For $1\le l\le m$ we claim

~~~math
              C_{li}\le\left(4^{-l}\binom{2l}{l}\right)^i
                         \le(l+1)^{-i/2}.                            \tag{6}
~~~

For a uniform frequency $y$ modulo $p$ put $f(y)=\prod_{a=0}^{i-1}\cos^2(\pi yx^a/p)$. The first collision probability in (6) is the frequency average of the product of $f(x^{hi}y)$ for $0\le h\lt l$, by Fourier inversion. Hölder bounds this by the average of $f(y)^l$. That average counts agreement between two independent sums of $l$ binary readings of the same block. By the assumed injectivity the two numbers of selected bits must agree at each position. The probability per position is $4^{-l}\sum_{a=0}^l\binom la^2=4^{-l}\binom{2l}{l}$. The second inequality follows by induction from the ratio $(2l+1)/(2l+2)$ between successive central probabilities.

Set $j=mi$. Since collision probabilities decrease under addition of independent noise, (6) gives $K_a\ge(i/2)\ln(a/i)$ for every $1\le a\le j$, by using $l=\lfloor a/i\rfloor$ when $a\ge i$. Thus

~~~math
 \begin{aligned}
 A_j&\ge(n+j-1)\frac i2\ln m-i\sum_{a=1}^{j-1}\ln(j/a)-njs
    \\ &\ge ni\left(\tfrac12\ln m-1-\ln2\right).
 \end{aligned}
~~~

Here the sum is at most $j$ by integration and $ms\le\ln2$. At the starting length we have $A_i=nF_i\le ni\ln2$.

The charge $V_i$ has a direct bound. For any interval of length at most $i$ its displacement determines all its digits, since distinct signed digit strings would give distinct readings after adding one to each digit. Consequently its log ratio inside $V(I)$ is $\ln2$ times the number of nonzero digits in that interval. Each site belongs to one interval per partition, so

~~~math
            V_i=i\ln2\sum_{r=0}^{n-1}Q(\xi_r\ne0)
                    \le ni(\ln2)/2 .
~~~

For the inequality, the displacement on all sites except $r$ is again a difference of independent binary readings before conditioning. Its mass at zero dominates its masses at $\pm x^r$, proving $Q(\xi_r=0)\ge1/2$. Substitute these estimates and $V_j\ge0$ in (4). Since $1+(5/2)\ln2<3$, this proves the first line of (2).

## From information to squared prediction gains

The reverse chain rule for the full conditioned word gives

~~~math
             \sum_{r=0}^{n-1}\mathbb E D_{\rm KL}(P_r\Vert u)=K_n .
~~~

Indeed, given all digits after $r$, the position $Z_{r+1}$ is known from $Z_n=0$ and is sufficient for the earlier digits. The divergence of the whole law from the original product is $-\ln C_n$.

Write $X(P)=\sum_a(P(a)-u(a))^2/u(a)$. Relative entropy from $u$ lies between $X(P)/8$ and $X(P)$. Indeed the upper bound follows from $\ln x\le x-1$ and the lower bound from Pinsker's inequality and $u(a)\ge1/4$. As $P_r$ is the conditional mean of $P_{r,k}$ given $Z_{r+1}$,

~~~math
 \begin{aligned}
    D_k&=\sum_{r=k}^{n-1}\mathbb E\big[D_{\rm KL}(P_{r,k}\Vert u)
                                            -D_{\rm KL}(P_r\Vert u)\big]
    \\ &\le \sum_{r=k}^{n-1}\mathbb E X(P_{r,k})
           = W_k+\sum_{r=k}^{n-1}\mathbb E X(P_r)
           \le W_k+8K_n .
 \end{aligned}
~~~

Sum this bound over $i\le k\lt mi$ and use $mK_n\le n\ln2$ to prove the second line of (2).

## Distances at which the extra prediction must matter

For either $G_k=D_k$ or $G_k=W_k$, if the hypotheses of (2) hold along inputs with $m\to\infty$, then

~~~math
       \boxed{\displaystyle
       \max_{\lceil i\sqrt{\ln m}\rceil\le k\lt mi}
                         \frac{kG_k}{ni}\ \ge\ \frac12-o(1).}        \tag{7}
~~~

Indeed $D_k\le n\ln3$ and $W_k\le8n$ by (1). Discarding the initial terms through distance $i\sqrt{\ln m}$ costs $o(ni\ln m)$. The remaining sum of $1/k$ is at most $\ln m+O(1)$. This proves (7).

By monotonicity there is also an obstruction at **every** fixed multiple of $i$ along such a sequence. Given $L\ge1$, choose a fixed integer $m_0>L$ so large that both right sides in (2) at $m_0$ are greater than $8L+1$. Apply (2) with $m_0$ once $m\ge m_0$. Discarding the terms with $k\lt\lceil Li\rceil$ costs at most $8Lni$. The remaining terms are bounded above by $G_{\lceil Li\rceil}$ each, giving

~~~math
                      G_{\lceil Li\rceil}\ge n/m_0 .
~~~

If uniform growth fails, use the [sequence at every sufficiently large bit length](the-first-return-of-the-normalized-binary-collision-count.md#why-the-two-tests-suffice) with its optional choice of $i$. There $b\to\infty$, $i$ is the degree of the unit, $i^2=o(n)$ and the coefficient range through $2^{i+1}$ is injective. The degrees tend to infinity, since at bounded degree the elementary symmetric function bound gives only finitely many minimal polynomials of measure below two. Thus

~~~math
               m=\min\{b,2^{i+1},\lfloor n/i\rfloor\}\longrightarrow\infty .
~~~

In particular a uniform upper bound strictly below $1/2$ in (7), even just for the rational prediction gains at this choice of $i,m$ when $m$ is large, would prove growth. One can use an unbounded set of bit lengths. This would require controlling the gain from seeing one additional position far in the past. The estimates here force a lower bound under failure of growth and leave that upper bound open.

## Predicting only the mean at every distance

There is a stronger obstruction on the reductions in the last paragraph. We give its finite hypothesis first. Fix $1\le k\le n/2$. Suppose a real orthogonal projection $\Pi$ of rank $i$ on $\mathbb R^{2k}$ is determined on ternary words by their readings of length $2k$. In other words, two such words with the same reading have the same projection. Equivalently the span of the differences of these pairs has codimension at least $i$.

Use the squared gains for the mean alone in both directions,

~~~math
 \begin{aligned}
 U_l^-&=\sum_{r=l}^{n-1}\mathbb E
       \big(\mathbb E[\xi_r\mid Z_{r-l},Z_{r+1}]
                            -\mathbb E[\xi_r\mid Z_{r+1}]\big)^2 ,
 \\ U_l^+&=\sum_{r=0}^{n-l-1}\mathbb E
       \big(\mathbb E[\xi_r\mid Z_r,Z_{r+l+1}]
                            -\mathbb E[\xi_r\mid Z_r]\big)^2 ,
                     \qquad U_l=U_l^-+U_l^+ .
 \end{aligned}
~~~

These are rational, and $U_l$ decreases by the same conditioning argument as for (1). Then

~~~math
 \boxed{\displaystyle
       kU_k\ \ge\ \sum_{l=k}^{2k-1}U_l
       \ \ge\ \frac{(n-2k+1)i}{2}-3n\sqrt{iks}-4nks .}                \tag{8}
~~~

### The projection retains variance under conditioning

Write $a_r=\mathbb E[\xi_r\mid Z_r]$ and $e_r=\xi_r-a_r$. The residuals are pairwise orthogonal in mean square by the Markov property. We have

~~~math
 \sum_r\mathbb E a_r^2\le K_n,\qquad
 \sum_r\mathbb E\big(\mathbb E[\xi_r\mid Z_{r+1}]\big)^2\le K_n,
 \qquad
 \sum_r(\mathbb E\xi_r^2-1/2)^2\le K_n/2 .
~~~

For the first two bounds, the divergence of a digit law of mean $a$ from $u$ is at least $a^2$. Test with $2a\xi$ in the relative entropy inequality and use $2\ln\cosh a\le a^2$. Apply the forward and reverse chain rules. For the last bound use Pinsker on the event that the digit is nonzero, then sum the marginal divergences, at most the full divergence. Also $\mathbb E\xi_r^2\le1/2$ by the omitted-site argument used for $V_i$.

For vectors $v$ write $v[t]$ for the block on $[t,t+2k)$. Use all $N=n-2k+1$ possible starts and let $w_r$ be the sum of diagonal projection entries at site $r$ over the blocks containing it. We have $0\le w_r\le2k$ and $\sum_r w_r=Ni$. By orthogonality and Cauchy–Schwarz,

~~~math
 \begin{aligned}
 L_e=\sum_t\mathbb E\|\Pi e[t]\|^2
     &=\sum_r w_r\big(\mathbb E\xi_r^2-\mathbb E a_r^2\big)
           \le Ni/2 ,
 \\ L_e&\ge Ni/2-\sqrt{2kNiK_n/2}-2kK_n .
 \end{aligned}
~~~

On the other hand $`\sum_t\mathbb E\|\Pi a[t]\|^2\le2kK_n`$. Expanding the square for $\xi=e+a$ and bounding the cross term yields

~~~math
          \sum_t\mathbb E\|\Pi\xi[t]\|^2
                  \ge Ni/2-3n\sqrt{iks}-2nks .                        \tag{9}
~~~

### Comparing with both endpoint predictions

The displacement of each block, scaled by $x^{-t}$, determines $\Pi\xi[t]$. Hence

~~~math
     \mathbb E\|\Pi\xi[t]\|^2
        \le\sum_{r=t}^{t+2k-1}
                       \mathbb E\big(\mathbb E[\xi_r\mid Z_t,Z_{t+2k}]\big)^2 .
~~~

For $r$ in the second half of this block the summand is at most the mean square of the predictor given $Z_t,Z_{r+1}$. Indeed one may reveal $Z_{r+1}$ and then drop $Z_{t+2k}$ by the Markov property. Here $l=r-t$ belongs to $[k,2k)$. For the first half use $Z_r,Z_{t+2k}$, with $l=t+2k-r-1$ in the same range. In each direction the pair $(r,l)$ specifies the start uniquely.

Sum over all starts. For a fixed $l$ the sum of these predictor squares is at most $U_l+2K_n$, since the mean square of each predictor splits into its squared gain and the mean square using just one endpoint. Combining this upper bound with (9) proves (8).

### Consequences on the sequence under failure

For the reductions with $i$ the degree of the unit, the hypothesis of (8) holds whenever $2k\ge i$. Indeed equality of ternary readings is preserved since the norm bound for their differences is $(2n)^i e^{nH}\lt p$ eventually, where $H$ is the log measure of the chosen unit. In the native power basis use the orthogonal projection onto the row space of the matrix of the $2k$ powers. It has rank $i$ and is determined by their reading. The slow choice of widths also gives $i\sqrt b=o(n)$ since $b\sim(\ln2)/H$.

Thus at **every** integer distance $i\le k\le i\sqrt b$, uniformly,

~~~math
 \boxed{\displaystyle
       \frac{kU_k}{ni}\ge\frac12-o(1),\qquad
       \max_{k\le l\lt 2k}\frac{lU_l}{ni}
                       \ge\frac1{2\ln2}-o(1).}                       \tag{10}
~~~

Indeed $ks/i=O(1/\sqrt b)$, and for the second inequality use $\sum_{l=k}^{2k-1}1/l=\ln2+o(1)$ in (8). In particular a uniform upper bound below the first threshold at even one distance in this range would suffice for growth. The distance can depend on the input. The two conditional means used in each difference are given by finite counts of agreeing pairs, with no projection required to evaluate them. A bound of the required sign remains open.
