# Independent families in the binary collision space

Let $n=\lceil\log_2p\rceil$ for a prime $p$, let $x$ have order at least $n$ in $\mathbb F_p^\times$, and let $I$ be **any** $m$ positions among $0,\ldots,n-1$. Put
~~~math
          Y=\sum_{i\in I}B_i x^i,\qquad
          A=-\ln\max_y\Pr(Y=y),\qquad S=\ln|\mathop{\mathrm{supp}}Y|
~~~
for independent fair bits. Uniformly as $m\to\infty$,
~~~math
     \boxed{\begin{aligned}
          A &\ge \left(\frac1{2\sqrt2}-o(1)\right)\sqrt m\,\ln m,
          \\ S &\ge \left(\frac1{\sqrt2}-o(1)\right)\sqrt m\,\ln m .
     \end{aligned}}                                                     \tag{1}
~~~
The same statements hold for a nontorsion algebraic unit in place of $x$ and any $m$ distinct integer exponents. This improves the fourth root in the [earlier bound for arbitrary positions](lower-bounds-in-the-number-of-retained-positions-at-every-eligible-multiplier.md). For consecutive powers, the existing [estimate for progressions](lower-bounds-in-the-number-of-retained-positions-at-every-eligible-multiplier.md) is stronger.

The underlying alternative involves a vector space defined entirely by the binary collisions. Take
~~~math
 \begin{aligned}
  M&=\left\langle a\in\{-1,0,1\}^I:\sum_i a_ix^i=0\right\rangle_{\mathbb Z},
  \\ V&=\mathbb Q^I/\mathop{\mathrm{span}}_{\mathbb Q} M,\qquad
  v_i=e_i\bmod\mathop{\mathrm{span}}_{\mathbb Q} M .
 \end{aligned}
~~~
Write $e_i$ for the coordinate vectors. For some absolute $c>0$ and all sufficiently large $m$, either
~~~math
                 A\ge c m\frac{(\ln\ln m)^3}{(\ln m)^6}               \tag{2}
~~~
or the $m$ tensors $v_i\otimes v_i$ are linearly independent. In the latter case every $J\subseteq I$ satisfies
~~~math
           |J|\le r_J(r_J+1)/2,\qquad
           r_J=\dim_{\mathbb Q}\mathop{\mathrm{span}}\{v_i:i\in J\}.       \tag{3}
~~~
Both the packing argument for $A$ and the counting argument for $S$ will use (3).

## From a large atom to independent squares

Suppose (2) fails. For the lattice objective at $u=\ln\sqrt2$ we have
~~~math
     \min_N ((m-h(N))u+\ln\det N)\le48A ,
~~~
where the minimum runs over all lattices of integer relations on $I$, $h$ is rank and $\det$ is covolume. This is the [arbitrary group comparison](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). Thus a minimizing lattice has rank at least $m/2$ and slope at most $96A/m$.

In the algebraic case take $\alpha=x$. By the echelon and Jensen argument on these rows, its log Mahler measure satisfies $H(\alpha)\le96A/m$. In the prime case the minimum slope at width $n$ is at most $96A/m$, by padding the rows. By [the first change of slope estimate (10) and exact transfer (3)–(4)](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md), the normalized objective $b$ at width $n$ is $O(A/m)$ and there is a nontorsion unit $\alpha$ of log measure at most $b$ at which all the binary collisions vanish. Indeed $\ln(1/b)/(256b)\ge\tfrac12\ln m$ for large $m$ under the assumed failure, and each collision row has norm at most $\sqrt m$.

In either case the lattice $M$ consists of relations at this unit and
~~~math
              H(\alpha)\ll c(\ln\ln m)^3/(\ln m)^6 .
~~~
Let $d$ be the number of conjugate classes of $\alpha$ modulo roots of unity. The product of the conjugates in one class is a nontorsion unit of degree $d$ and log measure $H(\alpha)$, as in the [product height argument](the-products-of-conjugates-and-a-square-root-rank-bound-for-every-mask.md#product-heights). Given any fixed large $C$, by choosing $c$ small enough we obtain
~~~math
                        \ln d>C(\ln m)^2 .
~~~
Indeed [Dobrowolski's lower bound](https://arxiv.org/pdf/1211.3110#page=2) is $\gg(\ln\ln d/\ln d)^3$ at large $d$ and the right-hand side is eventually decreasing. Bounded degrees are excluded by finiteness. Thus by [the height sum (2)](the-products-of-conjugates-and-a-square-root-rank-bound-for-every-mask.md), choosing $C$ sufficiently large, the sum of the heights of the distinct products of two conjugates exceeds $m^4$.

If $M=0$ then the independence is automatic. Otherwise choose independent generating rows from the defining family spanning its rational row space. By Hadamard $\ln\det M\le(m/2)\ln m$, since their integer span has finite index in $M$. In the [diagonal tensor inequality (6), with its stronger rank multiplier](the-products-of-conjugates-and-a-square-root-rank-bound-for-every-mask.md#the-diagonal-of-a-tensor-product), the right-hand side is at most $m^2\ln m$. The rank multiplier must be zero. This says that the entrywise products of vectors in $`V^*`$, realized as the rational orthogonal complement of $M$, span $\mathbb Q^I$. Equivalently the dual map sending the $i$-th coordinate vector to $v_i\otimes v_i$ is injective. This proves the alternative and (3) follows from the dimension of the symmetric square.

## Two consequences of the rank on every subset

Choose a rational basis and clear denominators so all $v_i$ can be treated as vectors in $\mathbb Z^k$ with $k=\dim V$. Any two binary words giving the same original value have the same vector sum, by construction. Consequently the maximum probability for the vector sum is at least the original maximum, and the original support is at least as large as the vector support. In the prime case the reverse implication need not be assumed.

Put $\epsilon=1/\ln m$ and $r=\lfloor(1-\epsilon)\sqrt{2m}\rfloor$. Under (3), any subspace of dimension at most $r$ contains at most $r(r+1)/2\le (1-\epsilon)m$ of the indexed vectors for large $m$.

### Packing for the largest atom

Greedily select $L=\lfloor\epsilon m/(2r)\rfloor$ disjoint independent families of size $r$. At the start of each selection more than $(1-\epsilon)m$ vectors remain, so this is possible. For $t\in(\mathbb R/\mathbb Z)^k$ the modulus of the characteristic function of the vector sum equals
~~~math
                        \prod_{i\in I}|\cos(\pi v_i\cdot t)|.
~~~
Fourier inversion bounds every atom by the integral of this product. Omit the factors outside the selected families and apply Hölder with exponent $L$ to each family. Within any one family the $r$ coordinates $v_i\cdot t$ are jointly uniform on the $r$-torus for Haar-distributed $t$, since the integer matrix has full row rank. Hence the maximum atom is bounded by
~~~math
        \left(\int_0^1|\cos(\pi t)|^L\,dt\right)^r
                         \le (C_0/\sqrt L)^r .
~~~
The integral estimate follows from Gaussian decay in the distance to the nearest integer. Since $\ln L=(1/2+o(1))\ln m$, this proves the first line of (1).

### Counting for the support

For any list of real vectors, the number of distinct subset sums is at least the number of linearly independent indexed subsets, including the empty set. Here is an induction. A zero vector can be dropped. For a nonzero last vector $v$, let $Z$ be the preceding support and project along $v$. On every occupied fiber the union of $Z$ and $Z+v$ has at least one more point than $Z$, by taking the last point in the direction of $v$. Thus the new support size is at least $|Z|$ plus the size of the projected support. Independent subsets omitting $v$ are counted before projection, and those containing $v$ correspond exactly to independent subsets of the projected list. The empty list starts the induction.

Build independent ordered lists of length $r$. At each step at least $\epsilon m$ choices lie outside the current span. Hence
~~~math
            S\ge\ln\frac{(\epsilon m)^r}{r!}
                 \ge r\ln(\epsilon m/r)
                 =\left(\frac1{\sqrt2}+o(1)\right)\sqrt m\ln m .
~~~
This proves the other line of (1), since (2) alone would imply both bounds for large $m$. The argument still permits $S/m$ to tend to zero.
