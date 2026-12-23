# Fourth moments in finite windows of powers

Let $P$ be the minimal polynomial of a nontorsion algebraic unit $\theta$ of degree $d$. Write $H=\ln M(P)$ and $L=\ln\ln d$. Suppose

~~~math
              d\to\infty,\qquad
              d(\ln d)^6\le n\le d(\ln d)^{15}.
~~~

Assume $HL^5\to0$. This includes $H\ln d\to0$ and allows arbitrary quotients of conjugates.

We put the columns $1,\theta,\ldots,\theta^{n-1}$ into Lewis position in the full real space of dimension $d$. Denote the transformed columns by $`c_i u_i`$, with

~~~math
    c_i>0,\qquad \|u_i\|=1,\qquad
             \sum_{i=0}^{n-1} c_i u_i u_i^{\mathsf T}=I_d .
~~~

**Theorem.** Uniformly in these widths,

~~~math
         \boxed{\displaystyle
             W(n)=\sum_{i,j\lt n} c_i c_j\langle u_i,u_j\rangle^4=o(d).}
                                                                    \tag{1}
~~~

Thus the [small fourth moment condition](the-energy-of-a-zonoid-with-small-fourth-moment.md#the-statement) holds for these finite zonotopes, with contracting, expanding and neutral coordinates all present whenever they occur. The proof replaces the contraction in the [infinite endpoint argument](controlling-endpoint-directions-by-fourth-powers-of-the-folded-trace.md) by contractions between finite windows and a comparison with an orthogonal matrix at each lag.

## Selecting a width

Write $`v_i`$ for the power basis column of $\theta^i$. At width $k\ge d$ use the [Lewis matrix and weights](../2026-12-19/lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word)

~~~math
       G_k=\sum_{i\lt k}\frac{v_i v_i^{\mathsf T}}{c_i(k)},\qquad
       G_k^{-1/2}v_i=c_i(k)u_i(k),\qquad D_k=\tfrac12\ln\det G_k .
~~~

All site indices start at zero. We recall the needed properties. The iteration replacing $`c_i`$ by $`\|G^{-1/2}v_i\|`$ using the displayed sum for $G$ contracts the sup distance of log weights by a factor $1/2$, by matrix order. The iteration increases with its input weights and decreases on the old columns when extra columns are added. Starting both lists from ones proves that adding columns decreases the old weights weakly and increases the matrix in positive semidefinite order. A common invertible change of the columns preserves the weights by uniqueness and changes the matrix by congruence. Thus for every $0\le s\le b$ multiplication by $\theta^s$ gives a contraction from the normalized space at $k$ to the one at $k+b$. In particular

~~~math
                     c_{i+s}(k+b)\le c_i(k).                          \tag{2}
~~~

The frame identity gives $`\sum c_i(k)=d`$ and $`c_i(k)\le1`$.

We have $`D_d=0`$ and

~~~math
                  0\le D_k\le kH+O(d\ln(2k)).                       \tag{3}
~~~

Indeed for the matrix $V$ of columns $`v_i`$ and $`B=G_k^{-1/2}V`$, Cauchy–Binet and Hadamard give

~~~math
      1=\sum_{|I|=d}\frac{|\det B_I|^2}{\prod_{i\in I} c_i(k)}
        \le \sum_{|I|=d}|\det B_I|
        =e^{-D_k}\sum_{|I|=d}|\det V_I|.
~~~

Evaluation at all conjugates multiplies each absolute determinant by $`|\mathop{\mathrm{disc}} P|^{1/2}\ge1`$. Each evaluated minor is bounded by $d^{d/2}e^{kH}$ by row norms, proving (3).

Suppose $W(n)\ge\epsilon d$ along a subsequence for fixed $\epsilon>0$. For every $3n/5\le k\le4n/5$ we have $`W(k)\gg_\epsilon d`$. Indeed cover the positions by the initial and final windows of length $k$, assigning the overlap to the first. On either part the columns at $n$ are $`C c_i(k)u_i(k)`$ for the local indices $i$ and a contraction $C$ by (2) and the matrix comparison. Write $`c_i',u_i'`$ for the corresponding weights and unit vectors at $n$. Drop the sites with $`c_i'<\delta c_i(k)`$ at total weight at most $2\delta d$. This costs at most $4\delta d$ in (1), since $`\sum_j c_j\langle u_i,u_j\rangle^2=1`$. On each retained part

~~~math
     \sum_i c_i'(u_i')^{\otimes4}
       = C^{\otimes4}\sum_i c_i(k)
             \left(\frac{c_i(k)}{c_i'}\right)^3 u_i(k)^{\otimes4}
~~~

has norm at most $\delta^{-3}\sqrt{W(k)}$ by nonnegativity of the fourth powers. The squared norm of the sum on both parts is exactly the retained contribution. Take $\delta=\epsilon/8$.

Choose a small fixed $\xi>0$, to be specified below, and put $b=\lfloor\xi n\rfloor$. There is a $k$ in the above range with

~~~math
 \begin{aligned}
   a&=D_{k+1}-D_{k-1}+H\ll H+d\ln n/n=o(L^{-5}),
   \\ \sum_{i\lt n/2}\big(c_i(k)-c_i(k+b)\big)&\ll \xi d .
 \end{aligned}                    \tag{4}
~~~

We require the second line in both orientations, using $`c_i(l)`$ or $`c_{l-1-i}(l)`$ throughout. Reversal amounts to taking powers of $\theta^{-1}$ and a common invertible change of the columns, so (2) holds in either orientation. Since the change by multiplication by $\theta^{l-1}$ is unimodular, the $`D_l`$ are unchanged. The average of the first line has the claimed bound by telescoping and (3). For the second line sum over widths for each fixed $`i<n/2`$. The differences telescope, leaving at most the first $b$ terms, with total at most $bd$ over those $i$. Nonnegativity and Markov's inequality give all three bounds together.

Fix this width and abbreviate $`c_i=c_i(k)`$, $`u_i=u_i(k)`$, $`p_{ij}=\langle u_i,u_j\rangle`$. We will choose the orientation below. We have

~~~math
      \max_{i\lt k} c_i\ll a,\qquad
             \sum_{i\lt k-1}|c_i-c_{i+1}|\ll a .                         \tag{5}
~~~

Indeed $`G_{k-1}`$ in the coordinates at $k$ is at most $`I-c_{k-1}u_{k-1}u_{k-1}^{\mathsf T}`$ by monotonicity. Taking determinants gives $`c_{k-1}\le2(D_k-D_{k-1})`$, and reversal gives the same for $`c_0`$. Since $`c_{i+1}(k+1)`$ is at most both $`c_i`$ and $`c_{i+1}`$, the total variation is at most $`2(c_0(k+1)+c_k(k+1))`$ by summing and using the common weight sum $d$. This proves (5).

## Comparing a compression of the shift with the folded trace

Choose $q\to\infty$ with $q\le L$ and $q H L^5\to0$, and put $N=\lceil dLq\rceil$. For $`0\le h<k`$ put

~~~math
       Z_h=\sum_{i\lt k-h}\sqrt{c_i c_{i+h}}\,u_{i+h}u_i^{\mathsf T},
       \qquad z_h=\mathop{\mathrm{tr}}Z_h .
~~~

Set $`Z_{-h}=Z_h^{\mathsf T}`$ and use zero for $`|h|\ge k`$. In particular $`Z_0=I`$. For $1\le h\le 2N$ let $A$ be multiplication by $\theta^h$ in the coordinates at $k$ and $`U_h`$ its orthogonal polar factor. In reversed orientation use $\theta^{-h}$. We prove

~~~math
        \sum_{i\lt k-h} c_i\|U_hu_i-u_{i+h}\|^2\ll ha,\qquad
                    \|Z_h-U_h\|_1\ll\sqrt{dha},                       \tag{6}
~~~

where the matrix norm is the sum of the singular values. At one step the sum of the positive logarithms of the singular values is at most $`D_{k+1}-D_k`$. Indeed the map to the coordinates at $k+1$ is a contraction, followed by the identity back to those at $k$. The latter has every singular value at least one by matrix monotonicity, and its determinant is $`e^{D_{k+1}-D_k}`$. The largest norm over all exterior powers is the product of all singular values greater than one. By submultiplicativity and $`|\det A|=1`$ this yields

~~~math
                 \sum_j|\ln\sigma_j(A)|\le 2ha .
~~~

Write $`A=U_h R`$. Then $`\mathop{\mathrm{tr}}(I-R)_+\le 2ha`$, using the positive part of a symmetric matrix. Since $`Au_i=(c_{i+h}/c_i)u_{i+h}`$, we have

~~~math
   c_{i+h}\left(1-\langle U_h u_i,u_{i+h}\rangle\right)
       \le c_{i+h}-c_i+c_i\langle u_i,(I-R)_+u_i\rangle .
~~~

Sum this using the frame identity and $`\sum_{i<k-h}|c_i-c_{i+h}|\ll ha`$ from (5). Replacing the weight on the left by $`c_i`$ costs $O(ha)$ again. This proves the first estimate in (6). For the second compare $`Z_h`$ with $`\sum_{i<k}c_i U_hu_i u_i^{\mathsf T}`$. Replacing $`\sqrt{c_i c_{i+h}}`$ by $`c_i`$ and omitting the last $h$ indices costs $O(ha)$ by (5). Cauchy–Schwarz and the first estimate cost $O(\sqrt{dha})$ for the directions. Here $ha=o(d)$.

For the roots $`\alpha_j`$ used in the chosen orientation define

~~~math
     s_h=\sum_j\left(\frac{\alpha_j}{\max(1,|\alpha_j|)^2}\right)^h .
~~~

Inversion merely conjugates the folded roots. We claim

~~~math
                       |\mathop{\mathrm{tr}}U_h-s_h|\ll ha .              \tag{7}
~~~

On $`|w|=1/2`$ consider $`f(w)=\ln|\det(I-wA)|-\ln|\det(I-wU_h)|`$. Factoring the latter matrix from the former and using $`\|w(I-wU_h)^{-1}\|\le1`$ gives

~~~math
             f(w)\le\sum_j\ln(1+|\sigma_j(A)-1|)\le 2ha .
~~~

Indeed $`|\det(I+Q)|\le\prod_j(1+\sigma_j(Q))`$ by expanding in exterior powers, and $`\ln(1+|x-1|)\le|\ln x|`$ for $x>0$. Jensen's formula gives nonnegative mean for $f$, hence its mean absolute value is $O(ha)$. The first Fourier coefficient in $w=e^{it}/2$, multiplied by $-4$, is

~~~math
     \sum_j\frac{\alpha_j^h}{\max(1,|\alpha_j|^h/2)^2}
                         -\mathop{\mathrm{tr}}U_h .
~~~

This follows by expanding the logarithm of each factor, reflecting any zero inside the circle, with the same formula at equality by integrability. For $`x=|\alpha_j|^h>1`$ the difference in modulus between the corresponding summand and the folded one is $O(\ln x)$, since it is $x-1/x$ through two and $3/x$ afterwards. The total is $O(hH)$, proving (7).

We need the estimate

~~~math
                \sum_{h=1}^{2N}|s_h|^4/h=o(d^3/(qL^5)).
~~~

Write $f$ for the size of each class of conjugates modulo torsion and $D=d/f$. The [class product](../2026-12-22/no-short-relations-between-distinct-lines-of-small-measure.md#passing-to-the-reduced-degree) gives a unit of degree $D$ with the same $H$. Consequently $D\to\infty$ by bounded-degree finiteness and $\ln D\gg H^{-1/3}$ by the [degree lower bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution). In particular $\ln D/L\to\infty$ since $HL^5\to0$. The [folded trace calculation before removal of the damping](controlling-endpoint-directions-by-fourth-powers-of-the-folded-trace.md#arithmetic-control-of-the-trace) now gives

~~~math
          \sum_{h\ge1}\frac{\rho^h |s_h|^4}{h}
           \le 4d^3 H+\tfrac12d^4\ln(1/\rho)
                          +O(fd^2\ln(1/(1-\rho))).
~~~

Indeed its pair-product multiplicity bound uses only the [independence of at most four distinct lines](../2026-12-22/no-short-relations-between-distinct-lines-of-small-measure.md#a-simultaneous-independence-theorem), which applies since $D\to\infty$ and $H\le1$ eventually. Taking $\rho=\exp(-d^{-3})$ proves the required estimate since $q L^5\ln d/D\to0$.

It follows that $`\max_{1\le h\le 2N}|s_h|^4\le 2N\cdot o(d^3/(qL^5))=o(d^4/L^4)`$. The errors in (6) and (7) are $O(\sqrt{dNa}+Na)=o(d/L)$ by (4). Consequently

~~~math
                    \max_{1\le h\le 2N}|z_h|=o(d/L).                  \tag{8}
~~~

## One interval with stable weights

From now on constants may depend on $\epsilon$. Since $W(k)\gg d$ and $`\sum_j c_j p_{ij}^2=1`$, there exist fixed $\tau,\gamma>0$ such that the sites $i$ satisfying

~~~math
                       \sum_{j:\ |p_{ij}|\ge\tau} c_j\ge\gamma
~~~

have weight $\gg d$. Indeed the pairs below $\tau$ cost at most $\tau^2 d$ and the other pairs on sites failing this test cost at most $\gamma d$. Call the qualifying sites good. Choose the orientation so that the first $\lceil k/2\rceil$ sites contain good sites of weight $\gg d$.

Take small fixed $\eta>0$ depending on $\tau$. Call a site in this first half regular if $`c_i(k+b)\ge(1-\eta)c_i`$. By (4) the total weight of irregular sites is $O(\xi d/\eta)$. Partition the first half into consecutive pieces of at most $b$ positions, using $O(1/\xi)$ pieces. Within a piece set

~~~math
             w_i=\max\{c_j:j\ge i,\ j\text{ regular in this piece}\}
~~~

with the empty maximum zero. Then $`w_i`$ is nonincreasing and

~~~math
       (1-\eta)w_i\le c_i,\qquad c_i\le w_i
                                  \quad\text{if }i\text{ is regular},
~~~

where the first inequality holds at every site by (2). Split each piece into intervals where $`t\le w_i<(1+\eta)t`$, using consecutive geometric levels of ratio $1+\eta$ starting at $t=(\ln d)^{-17}$. The unclassified regular sites cost at most $k(\ln d)^{-17}=o(d)$, and there are $`O_\eta(L)`$ intervals per piece since $`w_i\le1`$.

Discard intervals with more than a small fixed fraction $\delta$ of their weight on irregular sites. Their total weight is $O(\xi d/(\eta\delta))$. Choose $\delta$ sufficiently small in terms of $\tau$ and then $\xi$ sufficiently small. Discard also intervals with less than a sufficiently small fixed fraction of their weight on good regular sites. A total weight $\gg d$ remains. Thus one retained interval $I$ has weight $M\gg d/L$ and length $l\gg M/a$ by (5). In particular $l>4N$ eventually. Every site in $I$ has weight at least $(1-\eta)t$, and all regular sites have weight at most $(1+\eta)t$. Therefore

~~~math
        M\asymp tl,\qquad
        \#\{\text{irregular sites in }I\}=O(\delta l),\qquad
        \#\{\text{good regular sites in }I\}\gg l .                   \tag{9}
~~~

## From returns to a trace

Any family of good sites whose mutual correlations have modulus below $\tau^2/2$ has size $O(d)$. Indeed a fixed neighbor can have correlation of modulus at least $\tau$ with at most $2/\tau^2$ of those vectors. For $s$ such vectors the sum of their squared correlations with a unit vector is at most $1+(s-1)\tau^2/2$ by the row sums of the Gram matrix. Count neighbors with their weights, using the lower bound $\gamma$ per site and total weight $d$.

Partition $I$ into $\lceil l/N\rceil$ intervals of at most $N$ sites. One has $\gg N$ good regular sites by (9). The graph on those sites joining pairs with $`|p_{ij}|\ge\tau^2/2`$ has independence number $O(d)$, hence $\gg N^2/d$ edges since $N/d\to\infty$. This follows, for example, by retaining each vertex preceding all of its neighbors in a random ordering and applying Cauchy–Schwarz. Each lag occurs at most $N$ times, so at least $cN/d$ distinct positive lags $`h<N`$ have such a pair.

At each of these lags all pairs of regular sites in $I$ at distance $h$ have correlations of the same sign and modulus at least $\tau^2/4$. Indeed for starts $i\le j$ use the contraction from width $k$ to $k+b$ shifting by $j-i$. On the two unit vectors at $i,i+h$ the ratios of norms are $`c_j(k+b)/c_i`$ and $`c_{j+h}(k+b)/c_{i+h}`$. Both are between $(1-\eta)^2/(1+\eta)$ and one. Their normalized images have the correlation of sites $j,j+h$ at width $k+b$. Comparing with the unshifted contraction on $j,j+h$ gives the correlation at width $k$ up to $O(\eta)$. In both comparisons use Cauchy–Schwarz on $I-C^{\mathsf T}C$ for the contraction $C$. Choose $\eta$ sufficiently small.

Set

~~~math
       B=\sum_{i\text{ in the first half of }I}c_i u_i u_i^{\mathsf T},
                      \qquad b_h=\mathop{\mathrm{tr}}(B Z_h).
~~~

Here the first half uses $\lfloor l/2\rfloor$ sites, and $`0\preceq B\preceq I_d`$. At the selected lags, the signed sum of $`c_i p_{i,i+h}`$ over this half has modulus $\gg M$. All but $O(\delta l)$ starts have regular ends by (9), and the omitted starts have total weight $O(\delta M)$ by regularity at the start or the total irregular weight. Choose $\delta$ small enough. By (6) replacing this sum by $`\mathop{\mathrm{tr}}(B U_h)`$ and then by $`b_h`$ costs $O(\sqrt{dha})=o(M)$. Thus

~~~math
        |b_h|\gg M\qquad\text{at least }cN/d\text{ times for }0\lt h\lt N.
                                                                       \tag{10}
~~~

## A Gram matrix on the selected lags

Both $`b_h`$ and $`z_h-b_h`$ are real even positive definite sequences. Indeed each is a sum of autocorrelations of the coordinates of $`\sqrt{c_i}\,B^{1/2}u_i`$ or $`\sqrt{c_i}\,(I_d-B)^{1/2}u_i`$, respectively, extended by zero.

Let $`h_1,\ldots,h_r`$ be the distinct lags in (10) and put $`y=(b_{h_i})_{i=1}^r`$. We have $`0\lt b_0=\mathop{\mathrm{tr}}B\le M`$. Positivity for the difference sequence and then the Schur complement at lag zero in the Gram matrix for $b$ give

~~~math
          [z_{h_i-h_j}]_{i,j=1}^r
                 \succeq [b_{h_i-h_j}]_{i,j=1}^r
                 \succeq yy^{\mathsf T}/b_0 .
~~~

Bound the largest eigenvalue on the left by the maximum absolute row sum. Since $`z_0=d`$ and the lags are distinct, (10) gives

~~~math
           d+(r-1)\max_{1\le h\lt N}|z_h|
              \ge \frac{\|y\|^2}{b_0}\gg rM .
~~~

But $r\gg N/d\ge Lq$ and $M\gg d/L$, so $d=o(rM)$. This forces a nonzero lag with $`|z_h|\gg d/L`$, contradicting (8) and proving (1).
