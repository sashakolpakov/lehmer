# The doubling cost at all later widths and alphabets

Let $\theta$ be a nontorsion algebraic unit of degree $d$, with minimal polynomial $P$ and log Mahler measure $H$. Write $`A_N`$ for the distinct binary subset sums on the first $N$ powers of $\theta$ starting at one. Use $`jA_N`$ for the sum of $j$ copies, hence digits $0,\ldots,j$. All logarithms here are natural.

## Uniform bounds

As $d\to\infty$, for each fixed integer $t\ge2$ we have the following two conclusions.

* For $H\ln d\to0$ and $N\ge d(\ln d)^6$, uniformly for **all** integers $j\ge1$,

~~~math
          \ln\frac{|tjA_N|}{|jA_N|}=(\ln t+o(1))d .                  \tag{1}
~~~

* For $H\le10^{-5}$ and $N\ge d\exp(2(\ln d)^{3/4})$, uniformly for **all** integers $j\ge5$,

~~~math
 \boxed{\displaystyle
       \ln\frac{|tjA_N|}{|jA_N|}
                        =d\ln t+O_t(d/j)+o(d).}                     \tag{2}
~~~

In particular five copies have log doubling $O(d)$ without any decay hypothesis on $H$. For $j\to\infty$ arbitrarily slowly we recover the leading constant $\ln 2$ for doubling. The [dyadic test](a-dyadic-summability-test-using-five-and-ten-copies.md) uses the fixed choice $j=5$, $t=2$.

Both estimates transfer to reductions at any prime $p$ whenever

~~~math
                   NH+d\ln(tjN)<\ln p .                             \tag{3}
~~~

Indeed a nonzero difference of the longer digit readings has absolute norm at most $e^{NH}(tjN)^d$.

## The same multiple works at all later lengths

In both cases we will use a monic integral multiple $Q$ of $P$ of degree $D=d+a$ with $a=o(d)$ and constant term $\pm1$. Let $V$ have columns the first $N$ powers modulo $Q$ in the power basis. Write

~~~math
     B=V\{0,1\}^N,\qquad Z=V[-1/2,1/2]^N,\qquad
     T(w)=\{u\in\mathbb Z^w:Q\text{ divides }\sum_{i=0}^{w-1}u_iX^i\}.
~~~

In (1), take the [stable multiple with few extra roots](a-stable-recurrence-with-few-extra-roots.md#a-single-width-for-all-the-later-projections). Its early width $m$ lies between $d(\ln d)^5$ and $2\lceil d(\ln d)^5\rceil$. Use the [extension theorem](rounding-all-prefixes-into-one-entropy-estimate.md#the-extension-theorem) with $n=\lceil d(\ln d)^6\rceil$. Its hypotheses hold since $D/d\to1$ and $n/m\gg\ln d$. Thus, writing $`|Z|`$ for volume,

~~~math
            \ln |jB|=\ln|Z|+D\ln j+o(d) \qquad(j\ge1).              \tag{4}
~~~

For (2) use the [stable multiple at a longer width, (2)–(6)](a-longer-starting-width-for-doubling-at-small-measure.md#a-stable-recurrence-for-arbitrary-rates-tending-to-zero) with $L=\ln d$ and $T=L^{3/4}$. We use only its lattice construction. We record why this part remains valid at $`0<H\le10^{-5}`$ even if $H$ stays bounded away from zero.

1. When $`P(X)=P_0(X^e)`$ with maximal $e$, set $`d_0=d/e`$. The proof uses the ambient $L$ throughout. The estimates $H\gg(\ln L/L)^3$ and the analogous estimate for factors through degree $dL^5$ still hold, including bounded $`d_0`$. The excess bound (4) there holds with the same $`O(d_0L)`$. At threshold $\lambda=2H$ the initial codimension bound is still $(1/2+o(1))m$ at the initial width $`m=\lceil d_0e^T\rceil`$.
2. After choosing the neighboring widths, the multiple has log measure at most $`H+O(Le^{-T})<(\ln 2)/4`$. This suffices for unit end coefficients and [cyclotomic removal](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#the-polynomial-comparison). The small **difference** in measures excludes every additional nontorsion factor.
3. The [abelian subfield estimate](../2026-12-19/abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate) used to discard exceptional prime strides assumes only $H\le1$. With $\sigma=\max(1,\sqrt{HL\ln L})$ one still has $L\ln L/\sigma\ge\sqrt{L\ln L}$ and $\sigma=o(T)$. Thus all the comparisons in the extra degree estimate apply, giving $a\ll d\sigma/T=o(d)$ after substitution. No estimate requires $`d_0`$ to grow separately.

We obtain $`m\le3d e^T<N`$ with every rank-$`r`$ sublattice of $T(m)^\vee$ of determinant at least $e^{-\lambda r}$ and $\ln(\det T(m+1)/\det T(m))\le\lambda$ for covolumes in their spans.

The dual bound persists to $T(N)^\vee$. Indeed the quotient on adding a last shift has length at most $e^\lambda$ at every later step, since shifting the preceding orthogonalization trial is allowed. Projecting the new dual onto the old span gives a sublattice of the old dual, and its kernel lies in the rank-one lattice dual to the quotient. For any sublattice, multiply the covolumes of its projection and its intersection with that kernel to get a lower bound for its covolume. Induction gives the assertion.

## Filling the inner digit box for five or more copies

Let $E=\ker V$ and $M=T(N)$. In (2) the following covering holds,

~~~math
                 E=M+\big(E\cap[-3.2,3.2]^N\big).                   \tag{5}
~~~

Indeed [Letwin, Reis and Rothvoss, Corollary 4.2](https://hexagonmath.org/pdf/2612.01564v1#page=12) gives a dilation of the central cube section by at most $`\sqrt{I_0}/\tau(M^\vee)`$ if a smooth centered density on the cube has directional Fisher information at most $`I_0`$ along unit directions of $E$. Here $\tau$ is the minimum normalized sublattice determinant, at least $e^{-\lambda}$. Use the normalized product of the squared cosines on $[-\pi/2,\pi/2]^N$, zero outside. The square root has squared derivative norm one along every unit vector by integration and parity. Convolve that amplitude with a symmetric smooth probability kernel of arbitrarily small support, then normalize in $L^2$ and square. The resulting densities are centered with $`I_0\le4+o(1)`$ in an arbitrarily small enlargement of the cube. Thus the sup norm bound can be taken arbitrarily close to $`\pi e^\lambda<3.2`$. This is the [central section argument](../2026-12-21/a-finite-count-of-distinct-sums-with-a-bound-in-every-direction.md#one-quadratic-constraint-at-a-time) with just one constraint.

For $j\ge5$ every integer point of $V[9/4,j-9/4]^N$ belongs to $jB$. Choose a real preimage there and any integral preimage, available since the first $D$ columns form a basis. Their difference belongs to $E$. By (5) one may change the integral preimage by a member of $M$ to within $3.2$ of the real one in each coordinate. Then all integral digits lie strictly between $-1$ and $j+1$.

To allow five copies we need a smaller fundamental cell. Let $W=E^\perp$, $\Pi$ be the orthogonal projection to $W$, and $\Lambda=\Pi\mathbb Z^N$. Then $\Lambda^\vee=W\cap\mathbb Z^N$. By the [endpoint projection argument](a-stable-recurrence-with-few-extra-roots.md#the-dual-and-the-endpoint-projections), $`\|\Pi e_i\|^2\le2\lambda`$ since $N\ge2m+1$ eventually. For a rank-$`r`$ sublattice $U\subseteq\Lambda^\vee$, put a basis in the rows of an $r$ by $N$ matrix. A nonzero maximal minor is an integer of magnitude at least one. Its magnitude is at most $`\det U\,(2\lambda)^{r/2}`$, by first using orthonormal rows spanning the same space and applying Hadamard to their restricted columns. Thus $\tau(\Lambda^\vee)\ge1/\sqrt{2\lambda}$.

Use the same covering theorem in the subspace $W$ for $\Lambda$. Since $`\pi\sqrt{2\lambda}<0.03`$, each coset in $W/\Lambda$ has a representative in $W\cap[-0.03,0.03]^N$. Applying $V$ gives $\mathbb R^D=\mathbb Z^D+0.06 Z$ since $V\Pi=V$ and $V\mathbb Z^N=\mathbb Z^D$. There is a measurable fundamental domain in $0.06 Z$, obtained by moving each point of the usual half-open unit cube by the first feasible integer translate in a fixed enumeration.

Rounding points of the concentric translate of $(j-4.56)Z$ by this domain stays in the translate of $(j-9/2)Z$ just treated. Conversely the cells about points of $jB$ lie in a translate of $(j+1)Z$. Consequently

~~~math
              (j-4.56)^D|Z|\le |jB|\le(j+1)^D |Z| .                 \tag{6}
~~~

In logarithms the error from $`\ln|Z|+D\ln j`$ is $O(D/j)$ uniformly down to $j=5$.

## The kernel at the current scale

For the projection $\pi$ from power coordinates modulo $Q$ to those modulo $P$, put

~~~math
            C=2Z\cap\ker\pi,\qquad r_j=|jC\cap\mathbb Z^D| .
~~~

We use the [kernel comparison](finite-width-moments-and-the-ranked-representation-count.md#from-columns-to-representation-counts) at scale $j$ itself. The following estimates have no loss growing with $j$,

~~~math
 \begin{aligned}
       r_j\le r_{tj}&\le(1+4t)^a r_j,
       \\ |jB|\le r_j|jA_N|&\le j^D|Z|\exp(o(d)).
 \end{aligned}                                                       \tag{7}
~~~

Indeed cover $tjC$ by at most $(1+4t)^a$ translates of $jC/2$ by maximal packing of $jC/4$ in the kernel. Subtract one lattice point per occupied translate. Each fiber in $jB$ has at most $`r_j`$ points by subtraction as well.

For the upper bound choose one lift from $jB$ of each projected reading and add all $`r_j`$ lattice points in $jC$. They are distinct. For $a>0$ take $\epsilon=a/D$ and cover $jC$ by $(1+4/\epsilon)^a$ translates of $\epsilon jZ$ using the same packing. Attach the [fundamental cell with small volume cost](near-full-volume-for-binary-readings-of-a-stable-recurrence.md#filling-the-volume-in-logarithmic-size) to these lattice points. The log volume overhead above $`j^D|Z|`$ is at most

~~~math
             a\ln(1+4/\epsilon)+D\ln(1+\epsilon)+2D^2/N=o(d).
~~~

At $a=0$ only the final term is needed. This proves (7). Applying (4) or (6) to (7) at $j$ and $tj$ and subtracting proves (1) and (2).

## A consequence entirely in prime cycles

At an $N$-bit prime let $A$ be the binary set of the first $N$ powers of a multiplier of order at least $N$. Suppose that, along a sequence $N\to\infty$,

~~~math
    \ln|A|=o(N/\ln N),\qquad
                  K=\ln(|A+A|/|A|)\le N/(\ln N)^7 .
~~~

There is **no lower cutoff on doubling**. Uniformly over integers $1\le j\le N$,

~~~math
       \boxed{\displaystyle
             \ln\frac{|2jA|}{|jA|}=(1+o(1))K .}                     \tag{8}
~~~

In fact the [degree bound (3)](a-finite-list-from-small-doubling-on-a-fraction-of-the-subset-sums.md#a-degree-bound-for-a-small-part-of-one-row) gives a lift with $`H\le(\ln|A|)/N`$ and $d\ll K$. Its degree tends to infinity by finiteness at bounded degree and measure. Thus $H\ln d\to0$ and $N\ge d(\ln d)^6$. The norm test (3) holds even for $j=N$ and $t=2$. Apply (1) to both $j$ and one to get (8).

## All fixed moments without a lower cutoff on doubling

Under the hypotheses of (8), write $m$ for the $`|A|`$-th largest count of ordered representations of a residue as a sum of two members of $A$, with ties repeated. Then

~~~math
 \boxed{\displaystyle
     \ln\frac{|A|}{m}
        =\left(\frac{\ln(4/3)}{2\ln2}+o(1)\right)K .}                \tag{9}
~~~

In fact (8) and (9) remain true if the upper bound on $K$ is replaced by either $`\ln(|A|/m)=o(N/(\ln N)^7)`$ or $-\ln E=o(N/(\ln N)^7)$, where $E$ is the probability that $a+b-c$ belongs to $A$ for independent uniform $a,b,c\in A$. In each case we recover all the [fixed linear image moments (3)](finite-width-moments-and-the-ranked-representation-count.md#the-simultaneous-limit) with the normalizing dimension $K/\ln2$.

Here are the details. In the two alternative cases $`E\ge(m/|A|)^2`$ by summing the squares of the largest counts. The [energy subset bound](a-tauberian-bound-from-the-additive-energy-of-distinct-sums.md#positive-energy-forces-a-finite-list) gives a subset with log size loss and log doubling both $O(1-\ln E)$. Hence the [same lifting theorem](a-finite-list-from-small-doubling-on-a-fraction-of-the-subset-sums.md#a-degree-bound-for-a-small-part-of-one-row) applies with $d\ll1-\ln E$. Thus the proof of (8) still goes through.

At the unit, the [fourth moment theorem for all long widths](fourth-moments-at-all-long-binary-widths.md) gives $o(d)$ for the fourth moment of the Lewis directions of the power columns of $P$. Passing to $Q$ preserves this by the [projection comparison (5)](finite-width-moments-and-the-ranked-representation-count.md#adding-the-missing-coordinates), since $a=o(d)$. The other inputs to the [moment and rank proof](finite-width-moments-and-the-ranked-representation-count.md#from-columns-to-representation-counts) are the full log volume estimate (4) here and the cell estimate $`\ln(|Z+F|/|Z|)\le2D^2/N=o(d)`$ in (7). In particular that proof gives $`\ln(|A|/m)=(\tfrac12\ln(4/3)+o(1))d`$ and the fixed moment formulas. The required equality partitions survive reduction since $NH+d\ln(CN)=o(N)$ for every fixed $C$. By (1) we have $K=(\ln2+o(1))d$, proving all assertions.
