# How many dyadic widths can be skipped in the winning-degree bound?

Put $m_j=64\cdot2^j$. For the minimal polynomial $P$ of a nontorsion algebraic unit, let $P^{[m]}$ be the monic polynomial on the $`m`$th powers of its roots, with multiplicity. Use the coefficient one-norm and write

~~~math
 g_j=\min_P \ln(2^{\deg P}\lVert P^{[m_j]}\rVert_1),\qquad
 a_j=g_j/m_j,\qquad h=\inf_P\ln M(P).
~~~

Let $d_j$ be the least winning degree at this width. A positive lower bound for $h$ follows if $d_j\le C m_j/j^4$ only at indices in a prescribed sequence of gaps $\lfloor3\log_2\ln j\rfloor$. Its fraction of all dyadic indices tends to zero. On a general sampling sequence the precise sufficient condition below allows much longer gaps when they are rarer. The bound on these sampled winning degrees remains open.

## Comparing two sampled winners across a gap

Choose increasing integers $i_1,i_2,\ldots$ tending to infinity, and put $\ell_s=i_{s+1}-i_s$. Suppose $d_{i_s}\le C m_{i_s}/i_s^4$ for every sufficiently large $s$. Then $h>0$ provided

~~~math
 \liminf_{r\to\infty}
 \frac{i_r^3}{(\ln i_r)^3}\sum_{s\ge r}\frac{2^{\ell_s}}{i_{s+1}^4}=0.       \tag{1}
~~~

Indeed the log score of a degree-$`d`$ polynomial of log measure $H$ is between $mH+d\ln2$ and $mH+2d\ln2$. Test the winner at $m_{i_{s+1}}$ at both sampled widths. Subtracting gives

~~~math
 0\le a_{i_s}-a_{i_{s+1}}
    \le (2^{\ell_s+1}-1)(\ln2)\frac{d_{i_{s+1}}}{m_{i_{s+1}}}.        \tag{2}
~~~

The lower inequality follows from submultiplicativity under root squaring. The normalized scores decrease to $h$ by testing every fixed polynomial. A fixed benchmark gives $d_j=O(m_j)$ at all widths, hence $a_j\ge c_0(\ln j/j)^3$ for all sufficiently large $j$ by the degree-height bound and finiteness at bounded degree and measure. Sum (2) on the chosen tail. Under $h=0$ the sum on the left is $a_{i_r}$, contradicting (1). This proof uses only the winners at the indicated endpoints. The resulting positivity is equivalent to finiteness of the accumulated relative error of the level-four Eisenstein approximation. [Voutier's degree-height bound](https://arxiv.org/abs/1211.3110) · [Dyadic score estimates](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md) · [Accumulated modular error](the-accumulated-error-of-a-level-four-modular-fit-to-the-dyadic-scores.md#the-total-error-and-the-gap)

For example (1) follows whenever, for some $w(i)\to+\infty$ and all sufficiently large $s$,

~~~math
  \ell_s\le 3\log_2\ln i_s+\log_2\ln\ln i_s-w(i_s).                  \tag{3}
~~~

Indeed $2^{\ell_s}/\ell_s=o((\ln i_s)^3)$ uniformly on this tail. To see this use monotonicity of $2^u/u$ on integer $u\ge1$, separating off $\ell_s\le2\log_2\ln i_s$ if necessary. Since $(\ln v)^3$ increases and $v^{-4}\ge i_{s+1}^{-4}$ for $i_s<v\le i_{s+1}$, one obtains

~~~math
 \sum_{s\ge r}\frac{2^{\ell_s}}{i_{s+1}^4}
     \le o(1)\sum_{v>i_r}\frac{(\ln v)^3}{v^4}
     =o\left(\frac{(\ln i_r)^3}{i_r^3}\right).
~~~

In particular taking $\ell_s=\lfloor3\log_2\ln i_s\rfloor$ from a sufficiently large starting index gives the claimed zero-density sequence.

## Long runs of exceptions with a bounded total count

For each $J=2^t$ group the gaps by left endpoints $J\le i_s<2J$. Let $B_J=\sum_s(\ell_s-1)$ over this group and $L_J=\max_s(\ell_s-1)$, with maximum zero for an empty group. These quantities count all omitted indices of a gap in the block where it starts. Assume

~~~math
           B_J\frac{2^{L_J}-1}{\max(1,L_J)}=o\big(J(\ln J)^3\big).    \tag{4}
~~~

Then (1) holds. The convex chord for $u\mapsto2^u$ on $[0,L_J]$ gives $\sum_s2^{\ell_s}\le2J+2B_J(2^{L_J}-1)/\max(1,L_J)$ on the block. Divide by $J^4$ and sum the geometric dyadic tails. For example, under $B_J=O(\ln J)$, (4) allows $L_J\le\log_2 J+3\log_2\ln J-w(J)$ with any $w(J)\to+\infty$. Indeed if $L_J\le\tfrac12\log_2J$ the numerator is $O(\sqrt J\ln J)$, and otherwise $B_J/L_J=O(1)$.

## The spacing threshold for the numerical score inequalities

The second-order term in (3) has a limitation already for affine score functions. Fix any desired constant $K>0$ in the lower bound $H\ge K(\ln\ln D/\ln D)^3$. There is a family of positive slopes $H_s\to0$ and integer degrees $D_s$, with affine score $mH_s+D_s\ln2$, such that every sampled winner satisfies $D_s\le m_{i_s}/i_s^4$ when

~~~math
   \ell_s=\left\lceil3\log_2\ln i_s+\log_2\ln\ln i_s+b\right\rceil
~~~

for a suitable fixed constant $b$. This specifies abstract score functions satisfying the two score bounds, the root-squaring inequality, and the degree-height lower bound. The construction makes no assertion that polynomials realize those functions.

Take $D_s=\lfloor m_{i_s}/i_s^4\rfloor$, $H_s=A(\ln i_s/i_s)^3$. Since $\ln D_s\sim i_s\ln2$, choosing $A>K/(\ln2)^3$ and starting sufficiently late ensures the required height bound. The abscissa $X_s$ of the crossing between consecutive affine scores satisfies

~~~math
   \frac{X_s}{m_{i_s}}
    =\frac{(D_{s+1}-D_s)\ln2}{m_{i_s}(H_s-H_{s+1})}
    \sim\frac{(\ln2)2^{\ell_s}}{3A\ell_s(\ln i_s)^3}.
~~~

Indeed $D_{s+1}/D_s\sim2^{\ell_s}\to\infty$, and the derivative of $(\ln u/u)^3$ gives $H_s-H_{s+1}\sim3A\ell_s(\ln i_s)^3/i_s^4$. The last displayed ratio is bounded above by a fixed constant and has lower limit at least $2^b(\ln2)^2/(9A)$. Choose $b$ so this exceeds one. Then $m_{i_s}<X_s<m_{i_{s+1}}$ for every sufficiently late $s$. These ordered crossings and strictly decreasing slopes make label $s$ the unique winner at $m_{i_s}$, by consecutive comparison with every earlier and later label. Its limit infimum of slopes is zero. Thus a uniform improvement past this spacing, based solely on these three inequalities, would fail for an explicit family with the same degree-height constraints.
