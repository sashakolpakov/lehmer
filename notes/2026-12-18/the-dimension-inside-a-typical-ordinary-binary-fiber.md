# The dimension inside a typical ordinary binary fiber

Let $w_1,\ldots,w_n$ be a list in an abelian group. For a binary mask $B$ write $W=\sum_i B_i w_i$, let $Y$ count the different sums, and let $\mathcal F_y$ be the masks with sum $y$. All affine dimensions below are in the original real space $\mathbb R^n$ of masks. Choose a random set $A$ of sites by independent retention with probability $1/2$. Given $A$, let $\rho_A$ be the collision probability of two independent fair binary sums on this same set of sites. Define
~~~math
                   \Delta=\ln(Y\,\mathbb E_A\rho_A)\ge0 .
~~~
Each masked support lies inside the full support, giving the displayed sign. This quantity can be obtained solely by counting binary equalities at the original weights.

For a fair word let $C_y$ be the covariance matrix of the signs $2B_i-1$ conditional on $W=y$. For a symmetric matrix $T$ write $T_+$ for its positive part, with each negative eigenvalue replaced by zero. Then
~~~math
 \begin{aligned}
 \mathbb E\,\mathop{\mathrm{tr}}\bigl((I-C_W)_+^3\bigr)
                      &\le 16\Delta ,
 \\ \mathbb E(n-\dim_{\rm aff}\mathcal F_W)&\le16\Delta .
 \end{aligned} \tag{1}
~~~
Moreover for every integer $0\le a\le n$, one has
~~~math
  \mathbb E\max_{\mathop{\mathrm{codim}} L\ge a}
           \frac{|\mathcal F_W\cap L|}{|\mathcal F_W|}
                   \le \exp(\Delta/2-a/32).                            \tag{2}
~~~
Here $L$ is an affine subspace chosen separately in each fiber. This bounds the probability that the entire fiber has codimension at least $a$, and controls the fraction of words lying on its heaviest affine piece of that codimension.

For a nontorsion algebraic unit $\alpha$ of degree $d$ with $0<H=\ln M(\alpha)\le1/4$ and the weights $1,\alpha,\ldots,\alpha^{n-1}$, one has
~~~math
               \Delta\le C n H e^{-c/H}+d\ln(1+2n)                     \tag{3}
~~~
for absolute positive constants $c,C$. Thus when $d\ln(1+2n)\le n H e^{-c/H}$, the expected codimension is $O(nH e^{-c/H})$. Through each word $B$ the differences $B'-B$ with $B'$ in its fiber span a space of dimension $\dim_{\rm aff}\mathcal F_W$. A basis can be taken from these differences, yielding that many linearly independent signed relations each realizable by changing bits of the same word. Their supports can overlap. The logarithm of the fiber size alone gives the weaker expected codimension bound $\ln Y/\ln2$, since projection onto a suitable set of $r$ coordinates injects a binary set of affine dimension $r$ into the $r$-cube.

## Entropy curvature under a random choice of remaining sites

Allow any input law $P$ on the cube, and put $D=n\ln2-\mathsf H_P(B)$, its relative entropy against the fair law. All entropies are in nats. Use $C_y$ now for the covariance in this law. For a fixed $A$ define
~~~math
  f(A)=|A|\ln2-\mathsf H_P(B_A\mid W,B_{A^c}),\qquad
  F(u)=\mathbb E_{A\sim u} f(A),
~~~
where $A\sim u$ means independent site retention with probability $u$, independent of the word. Then
~~~math
           0\le F(1)-F(1/2)\le\Delta+2D .                             \tag{4}
~~~
Indeed $F(1)=D+\mathsf H_P(W)\le D+\ln Y$. For fixed $A$ let $\mu_A$ be the **fair** law of the masked sum and write $W_A=\sum_{i\in A}B_i w_i$. Given $W,B_{A^c}$ the inside bits have at most $2^{|A|}\mu_A(W_A)$ possibilities, so $f(A)\ge\mathbb E_P[-\ln\mu_A(W_A)]$. The relative entropy inequality applied to the joint law of the half-retained mask and the word gives
~~~math
       \mathbb E_{A,P}[-\ln\mu_A(W_A)]
            \ge -\ln\mathbb E_{A,{\rm fair}}\mu_A(W_A)-D
            =-\ln\mathbb E_A\rho_A-D.
~~~
For example this inequality is Jensen applied under the new law to $\mu_A(W_A)$ divided by the likelihood ratio on its support.

To see monotonicity and concavity, express $f(A)$ as $|A|\ln2-\mathsf H_P(B\mid W)+\mathsf H_P(B_{A^c}\mid W)$. Differentiate the multilinear expectation first in each inclusion probability and then set all probabilities to $u$. This gives
~~~math
 \begin{aligned}
 F'(u)&=\sum_i \mathbb E_{A\sim u}
           \bigl[\ln2-\mathsf H_P(B_i\mid W,B_{A^c})\bigr]_{i\in A},
 \\ -F''(u)&=\sum_{i\ne j}\mathbb E_{A\sim u}
              \bigl[I_P(B_i;B_j\mid W,B_{A^c})\bigr]_{i,j\in A}.
 \end{aligned}
~~~
Brackets mean that the indicated sites are forced into $A$, while the other sites are retained independently. The second sum runs over ordered pairs. Both right sides are nonnegative for any input law.

For $0<u\le1$, write $Z=(W,A,B_{A^c})$, let $C_Z$ be the conditional sign covariance and let $P_A$ be the diagonal projection onto the retained sites. The rows and columns of $C_Z$ outside $A$ vanish. At a retained site with conditional sign mean $m$, the squared diagonal discrepancy is $m^4\le m^2$, bounded by twice the relative entropy of the bit against a fair bit by Pinsker's inequality. For two retained sites the conditional covariance is the difference of expectations of their sign product under their joint law and the product of their marginals. Its square is at most twice the relative entropy between those laws, again by Pinsker. Averaging and accounting for the probabilities of retaining the specified sites gives
~~~math
          \mathbb E_P\|C_Z-P_A\|_{\rm F}^2
                \le 2u F'(u)-2u^2 F''(u).                             \tag{5}
~~~
Here $`\|\cdot\|_{\rm F}`$ denotes the Frobenius norm and expectations include the independent choice of $A$.

## Integrating over the retention probability

Conditional variance decomposition gives $C_y\succeq\mathbb E_P[C_Z\mid W=y]$. Also $\mathbb E_P[P_A\mid W=y]=uI$. For a unit eigenvector $v$ of $C_y$ with eigenvalue $\lambda$ this gives
~~~math
 \begin{aligned}
 u-\lambda&\le\mathbb E_P[(P_Av)^{\mathsf T}(P_A-C_Z)v\mid W=y]
 \\ &\le\bigl(u\,\mathbb E_P[\|(P_A-C_Z)v\|^2\mid W=y]\bigr)^{1/2}.
 \end{aligned}
~~~
Indeed $P_A(P_A-C_Z)=P_A-C_Z$, and the second line uses Cauchy–Schwarz. Take the positive part and square, sum in an orthonormal eigenbasis, average over $y$ and apply (5). Thus, counting eigenvalues with multiplicity,
~~~math
  S(u)=\mathbb E_P\sum_{\lambda\in{\rm spec}(C_W)}
             (1-\lambda/u)_+^2
       \le 2(F'(u)-uF''(u))=-2u^2(F'(u)/u)' .
~~~
Use $F'(1)\ge0$ to integrate from $s$ to $1$, obtaining $`F'(s)\ge (s/2)\int_s^1 S(u)u^{-2}\,du`$. Integrating again over $1/2\le s\le1$ and using (4) gives
~~~math
 \Delta+2D\ge F(1)-F(1/2)
       \ge \frac14\int_0^1 (1-1/(4u^2))_+ S(u)\,du .
~~~
The weight $(1-1/(4u^2))_+$ and the simpler weight $3u^2/4$ both integrate to $1/4$. The first minus the second changes sign once, from negative to positive at $u=1/\sqrt3$. Since $S$ is nondecreasing, subtracting $S(1/\sqrt3)$ from $S(u)$ in their difference shows that replacing the first weight by the second can only decrease the integral. For a single eigenvalue the resulting contribution is
~~~math
 \frac{3}{16}\int_0^1 (u-\lambda)_+^2\,du
                   =\frac1{16}(1-\lambda)_+^3 .
~~~
This proves the first bound in (1) with $\Delta+2D$ replacing $\Delta$. The rank of $C_y$ equals the affine dimension of the conditional support, since its nullspace consists exactly of the linear forms constant on that support. Each null direction contributes one to the trace. This proves the second bound for arbitrary input laws with the same replacement, hence both claims in (1) for fair bits.

For (2) take a maximizing affine subspace $L_y$ in each fiber, and let $\gamma$ be the probability that a fair word belongs to $L_W$. Condition the fair cube on this event, so $D=-\ln\gamma$. The new conditional support at every attained endpoint has codimension at least $a$. The preceding bound gives $a\le16(\Delta-2\ln\gamma)$, proving (2).

## Application at the original powers

For the algebraic unit, the native collision estimate on independently retained sites gives $\mathbb E_A\rho_A\le\exp[-nH(1-Ce^{-c/H})]$ at retention $1/2$. The embedding bound gives $Y\le(1+2n)^d e^{(n-1)H}$. For the latter, divide the coordinate at each embedding $z$ by $\max(1,|z|)^{n-1}$, counting complex pairs twice. The rescaled points have sup norm at most $n$ and mutual sup distance at least $e^{-(n-1)H/d}$ by the nonzero integral norm of each difference. Disjoint balls of half this radius give the asserted count by comparing real $d$-dimensional volumes. Together these inequalities prove (3). [Fair collision after independent site retention](../2026-12-12/the-mahler-exponent-of-the-zero-sector-for-adjacent-swaps.md#a-fair-collision-on-independently-retained-sites)

For the first $n$ powers of a root $x$ modulo a prime $p$ of the minimal polynomial, the same estimates hold whenever $d\ln n+(n-1)H<\ln p$. Indeed a nonzero native difference has absolute norm at most $n^d e^{(n-1)H}<p$ and hence cannot vanish at the reduction. Every equality of fair or masked words is then identical at the two inputs. In particular this applies at $n=\lceil\log_2 p\rceil$ when $H\to0$ and $d\ln(2n)=o(n)$. The relations and affine dimensions in (1) and (2) still concern the original binary masks even when their endpoint lies in a finite cyclic group.
