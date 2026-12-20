# Primitive returns counted at one expanding conjugate

Write $A_k$ for the number of primitive sums of $k$ distinct signed powers of an algebraic unit $\beta$ equal to zero, up to translation of all the integer exponents and overall reversal of signs. Primitive means that no proper nonempty subsum vanishes with its signs unchanged. There is **no restriction on the span**. Our convention counts half the orientations in the [earlier binary tree estimate](../2026-12-11/counting-primitive-signed-power-relations-by-arity-at-an-expanding-conjugate.md).

Suppose $\beta$ has a **real** conjugate of modulus $e^g>1$. With absolute constants, for all sufficiently small $g>0$ and every $k\ge2$,

~~~math
                \boxed{\displaystyle
                 A_k \le C\left(\frac{2+C\sqrt g}{g}\right)^{k-2}.}   \tag{1}
~~~

In particular, along any sequence of Salem numbers with $H=\ln M(\beta)\to0$,

~~~math
                  H\sup_{k\ge2} A_k^{1/(k-1)}\longrightarrow 2 .      \tag{2}
~~~

Here the expanding conjugate has $g=H$. The upper bound in (1) needs just the real equality at that one conjugate. It works also for primitive sums defined directly at any real base of modulus $e^g$. For a negative base, absorb the parity of each exponent into its sign. Translation of the exponents may then reverse all signs, which does not affect the count.

The proof uses a transfer integral for **signed** choices. A very small nonzero partial sum would make the next gap hard to count. We replace such a sum by a single term, sort again by magnitude, and count a tree of these replacements.

## An integral for signed additions

Fix $1/2\le \gamma<1$ and put $\kappa=1-\gamma$. Let $U$ have density $\gamma u^{\gamma-1}$ on $(0,1)$ and $S$ be an independent fair sign. Take independent copies $(U_i,S_i)$ and put

~~~math
     X=\sum_{j\ge1} S_j\prod_{i=1}^j U_i,\qquad
     f(r)=\kappa\,\mathbb E|r-X|^{-\gamma}.
~~~

The expected sum of absolute values is $\gamma\le1$. The law of $X$ is symmetric and equals the law of $U(X'+S)$ for an independent copy $X'$ independent of $U,S$. Conditioning on $U$ and changing variables gives, at every $r>0$,

~~~math
          f(r)=\frac\gamma2\int_r^\infty
               \big(f(t+1)+f(|t-1|)\big)\,\frac{dt}{t}.                \tag{3}
~~~

Indeed the factor $u^{-\gamma}$ from scaling the kernel cancels all but $du/u$ in the density. Nonnegative integration first gives (3) allowing infinity. Since the integral of $\kappa |t-x|^{-\gamma}$ on any interval of length $b$ is at most $2b^{1-\gamma}$, the function $f$ is locally integrable. By (3) it is nonincreasing on the positive axis and hence finite there.

Uniformly in the parameter,

~~~math
 \begin{aligned}
   c\kappa(1+r)^{-\gamma} &\le f(r)\le 2r^{-\gamma} &&(r>0),
                        \\ f(2)&\ge c,
                        \\ f(\eta)&\le C\ln(2/\eta) &&(0<\eta\le1/2).
 \end{aligned}                                                       \tag{4}
~~~

The first lower bound uses $\Pr(|X|\le2)\ge1/2$ and the upper bound uses the interval estimate on $[0,r]$. For the second line, $X'$ lies in $[2,7]$ with probability bounded below absolutely. Indeed start with an independent tail in $[0,4]$, which has probability at least $3/8$ by symmetry and the first moment. Apply three successive maps $x\mapsto u(x+1)$ with $u\ge0.95$, an event of probability bounded below uniformly in $\gamma$. Now condition on that range for $X'$ and on $S=1$. The law of $U(X'+1)$ has density at least $1/16$ on $[2,3]$ up to endpoints. Integrating $\kappa|2-x|^{-\gamma}$ there proves the claim. For the last bound, subtract (3) at $1/2$ from (3) at $\eta$. Both arguments of the integrand on the resulting interval are at least $1/2$.

## A discrete estimate allowing arbitrary offsets

Suppose some signed real terms are being read in nonincreasing order of their absolute values. After each term let $r$ be the absolute partial sum divided by the magnitude of that last term. If the log ratio of successive magnitudes is $s\ge0$, the next value is one of

~~~math
                        r e^s+1,\qquad |r e^s-1|.
~~~

Each corresponds to one relative sign when $r>0$. We allow the possible $s$ to lie on **any** translate of $g\mathbb Z$, restricted to $s\ge0$. Only continue while the residual is bigger than $\eta$, with $0<\eta\le1/2$.

For $r>\eta$, sum $f$ of the next value over all these gaps and signs for which the next value is bigger than $\eta$. The result is at most

~~~math
      B f(r),\qquad B=\frac1g\left(
        \frac2\gamma+Cg\big(\ln(2/\eta)+\kappa^{-1}\big)\right).       \tag{5}
~~~

To see this replace $f(y)$ by $f(\max(y,\eta))$ in both branches and allow every gap. This gives an upper bound. The plus branch is decreasing and the other is increasing then decreasing, allowing a constant part or a missing increasing part. For such a nonnegative function on the half-line the sum on a translated grid of spacing $g$ is at most the integral divided by $g$ plus twice the supremum. Compare each grid point with the interval of length $g$ towards the maximum, omitting at most the two points bracketing it. The two integrals together are at most $2f(r)/\gamma$ by (3) with $t=r e^s$. For $r\le2$ both suprema are at most $C\ln(2/\eta)f(r)$ by (4). For $r>2$ use $f(r-1)\le C f(r)/\kappa$ instead. This proves (5).

Starting with $r=1$, consider $l\ge2$ ordered terms. Their magnitudes are prescribed up to a separate integer power of $e^g$ on each term. Each successive gap thus has its own prescribed grid offset. Count relative shifts and relative signs up to common shift and overall sign, requiring all proper prefix residuals to exceed $\eta$.

* If the last residual must be zero, the count is at most $C B^{l-2}$.
* If the last residual must lie in $(0,\eta]$, the count is at most $C(g+\eta)B^{l-1}$.

Indeed the sum of $f$ after the first $l-1$ terms is at most $B^{l-2}f(1)$ by iteration. A last choice in either case requires $r\le1+\eta$, where $f(r)\ge c$. At zero there is at most one final gap and sign. In the second case the only possible sign is subtraction and the final gap lies in an interval of length $\ln((1+\eta)/(1-\eta))\le 3\eta$. This gives at most $1+3\eta/g$ choices. The two claims follow from (4) and $B\ge1/g$.

## Replacing small partial sums

Start with the original signed powers as singleton blocks. The value of a block is the sum of its terms. Sort the blocks by nonincreasing magnitude of these values, breaking ties arbitrarily. Take the shortest nonempty prefix of blocks whose sum has magnitude at most $\eta$ times the magnitude of the last block of that prefix. There is such a prefix because the total vanishes. It has size at least two. Replace it by its sum and sort again. Only the last replacement can be zero by primitivity. The procedure terminates and specifies a rooted plane tree with $k$ leaves, ordering the children by the order used in their replacement.

Given the normalized shapes at the children of a node, their values are specified up to independent signs and integer powers of $e^g$. Thus the previous estimates apply, even though a child value can be arbitrarily small. The relative shifts and signs determine the normalized shape of their union. For an upper bound one can ignore conflicts of sites and any conditions involving blocks outside that node. A leaf has just one normalized shape.

For a fixed tree with $b$ internal vertices of arities $l_v$, the sum of $l_v-1$ is $k-1$. Using the zero estimate at the root and the other estimate elsewhere bounds the number of shapes by

~~~math
                 C B^{k-2}\big(C(g+\eta)\big)^{b-1}.                  \tag{6}
~~~

There is no labeling factor since the ordered tree and the relative shifts already reconstruct every leaf position. In preorder the root is internal. Choosing the other $b-1$ internal positions, then the positive integers $l_v-1$ summing to $k-1$, gives at most

~~~math
              \binom{k+b-1}{b-1}\binom{k-2}{b-1}
~~~

trees. Since $b\le k-1$, summing (6) costs at most the extra factor $(1+\sqrt{C(g+\eta)})^{3k}$, by expanding powers with exponents $2k$ and $k$ and retaining the equal-index terms. Take $\eta=g$ and $\kappa=\sqrt g$ in (5). Absorbing the extra factor proves (1).

## Why the leading constant is sharp on a hypothetical Salem sequence

For a Salem source $\beta$ let $Z_n(z)$ count signed returns in $[0,n)$ with weight $z$ per occupied site, including the empty return. For $0<z\le1/2$,

~~~math
       \ln(1+2z)-H\le\liminf_{n\to\infty}\frac{\ln Z_n(z)}n
            \le 2\sum_{k\ge2} A_k z^k.                              \tag{7}
~~~

For the first inequality take two independent binary words with a common digit bias $p$ satisfying $p(1-p)/(p^2+(1-p)^2)=z$. Their collision probability is $Z_n(z)/(1+2z)^n$. The number of distinct sums is at most $e^{nH+O_\beta(\ln n)}$ by counting algebraic integers in the embedding box. Cauchy–Schwarz gives the bound. For the second inequality decompose each return into primitive parts and count arbitrary subsets of the possible translated and oriented parts. There are at most $2n$ placements per shape. These are the [binary endpoint estimates](../2026-12-11/counting-primitive-signed-power-relations-by-arity-at-an-expanding-conjugate.md#counting-ordinary-binary-endpoints).

Here $H=g$. Equation (1) gives the upper limit in (2). If the lower limit failed, pass to a subsequence with $A_k\le((2-\varepsilon)/H)^{k-1}$ for every $k$ and some fixed $0<\varepsilon<1$. Put $z=(1+\varepsilon/4)H/2$. Then $A_k z^{k-1}$ is bounded by a summable geometric sequence uniformly and tends to zero for every fixed $k$ by (1). The right side of (7) is $o(H)$ while the left side is asymptotic to $\varepsilon H/4$, a contradiction.

In the [critical weight test](../2026-12-18/a-single-weight-at-the-critical-value-or-more-primitive-returns.md), on Salem inputs where the returns lift and $a/H\to1$, (1) rules out the large critical value alternative for every fixed tolerance. Its lower bound would require a primitive base $(2+\gamma)/a$ with $\gamma>0$ fixed. The small critical value alternative remains. The error in (1) does not give a strict upper bound below $2/(e^H-1)$, and the argument gives no uniform Salem gap.
