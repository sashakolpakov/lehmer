# Near-minimal coverage by two-term reciprocals with growing doubling

We obtain exact coverage of a prime cycle by asymptotically the least possible number of dilates, allowing the log doubling cost and the number of rows to grow. Even when extra rows are used, the maximum individual log gain is asymptotically minimal. The multipliers are reciprocals of two-term sums with exponents in one arithmetic progression.

A power of the lifted unit can have lower field degree. We use several residue classes in each block to keep all the original embeddings. A short polynomial relation separates the original algebraic component of a possible dual obstruction. The resulting algebraic integer would have norm divisible by $p^{d-1}$ and by the norms of the coprime parts of the denominators, where $d$ is the original degree. Together these factors exceed the archimedean upper bound. The argument needs no uniform starting length for the [central boxes at fixed units](optimal-coverage-by-reciprocals-of-two-term-binary-sums.md#a-finite-list-of-lifts).

## The statement at one prime

Let $p$ have $n$ bits and let $x$ have order at least $n$ in $`\mathbb F_p^\times`$. Write

~~~math
     A=\sum_{a=0}^{n-1}\{0,x^a\},\qquad S=\ln|A|,\qquad
     g(y)=\ln\frac{|A+yA|}{|A|},\qquad b=\ln p .
~~~

Assume along a sequence that

~~~math
             n\to\infty,\qquad S=o(n),\qquad
                        g(1)\ln(8n)=o(S).                              \tag{1}
~~~

Use the [ordinary lift](a-uniform-lower-bound-for-every-dilate-of-ordinary-binary-sums.md#in-one-prime-cycle). This is a nontorsion algebraic unit $\theta$ reducing to $x$ with

~~~math
   d=[\mathbb Q(\theta):\mathbb Q]\ll g(1),\quad
   H=\ln M(\theta)\le S/n,\quad D=d\ln(8n)=o(S).
~~~

In fact it suffices to start with any such lift with $H\le S/n$ and $D=o(S)$, without the bound on $d$ in terms of doubling. The embedding box for the binary sums has radii $`n\max(1,|\sigma\theta|)^n`$. The [packing estimate (4)](../2026-12-22/all-dilates-of-two-large-subsets-at-the-same-prime.md#heights-and-two-packing-estimates) gives $S=nH+O(D)$. In particular $S\to\infty$ and $H\to0$.

Take the first power of two $Q$ for which

~~~math
   Q/c=1024,\qquad c=[\mathbb Q(\theta):\mathbb Q(\theta^Q)] .
~~~

This exists since $c\le d$ and in one squaring the degree either stays fixed or halves.

**Theorem.** For a sufficiently large absolute constant $C$, take any positive integer $k$ with

~~~math
     \eta=\sqrt{\frac{kD}{n}+\frac{ck^2S}{n^2}}=o(1),
         \qquad k+1\ge(1+C\eta)\frac{b}{S}.                            \tag{2}
~~~

Set $U=(b-S)/(ck)$. Eventually there is a positive integer $j$ with $Q(j+k)\le n$ and

~~~math
 \boxed{\begin{aligned}
     y_i&=(1+x^{Q(j+i)})^{-1}\quad(0\le i\lt k),&
               A+\sum_{i=0}^{k-1}y_i A&=\mathbb F_p,
     \\ QjH&=cU(1+O(\eta)),&
                   \max_i g(y_i)&=cU(1+O(\eta)).
 \end{aligned}}                                                        \tag{3}
~~~

All denominators are nonzero. Every set $`I\subseteq\{0,\ldots,k-1\}`$ satisfies

~~~math
  \boxed{\displaystyle
      \ln\left|A+\sum_{i\in I} y_i A\right|
                =S+|I|cU+O(\eta b).}                                 \tag{4}
~~~

Every cover $`A+\sum_{i<k} z_i A=\mathbb F_p`$ has $`\sum_i g(z_i)\ge b-S-g(1)`$ by the [different-summand inequality used for the fixed-doubling bound](optimal-coverage-by-reciprocals-of-two-term-binary-sums.md#a-theorem-in-one-prime-cycle). Since $g(1)=O(D)$ by packing, the maximum in (3) is asymptotically optimal.

At the lower end of (2) we obtain a cover with

~~~math
        \boxed{\displaystyle k+1\le\left(1+O\left(\sqrt{D/S}\right)\right)
                         \frac{b}{S}+1 .}                             \tag{5}
~~~

Indeed take $k+1=\lceil(1+C'\sqrt{D/S})b/S\rceil$ with $C'$ a sufficiently large absolute constant. For this choice $\eta=O(\sqrt{D/S})$ since $c\le d$, with the implied constant independent of the fixed multiple for all sufficiently large inputs. The counting lower bound is $b/S\to\infty$. Thus (5) is asymptotically optimal **without any degree-preservation assumption**. At the other end, (2) allows $k/(b/S)$ to tend to infinity sufficiently slowly, giving a cover with $`\max_i g(y_i)=o(S)`$.

## A list with large joint index

Put $\beta=\theta^Q$, $z=x^Q$, $E=\mathbb Q(\beta)$, $F=\mathbb Q(\theta)$ and $L=\mathbb Z[\beta]$. Write $P$ for the minimal polynomial of $\beta$. Let $a=\deg P=d/c$, $h=\ln M(\beta)=1024H$ and $m=\lfloor n/Q\rfloor$. We have

~~~math
   mh=S/c+O(D/c),\qquad h=o(1),\qquad D/S\ll\eta^2,\qquad
   U\asymp n/(ck),\qquad D/(cU)+kh/U\ll\eta^2 .                        \tag{6}
~~~

These follow from (2) and $S=nH+O(D)$. Also $k\to\infty$. Choose a sufficiently large absolute constant $`C_0`$, before choosing $C$, and put

~~~math
           J=\left\lceil(1+C_0\eta)U/h\right\rceil,\qquad
           M=\lceil\eta J\rceil .
~~~

Then $J\asymp U/h$, $k/J\ll\eta^2$ and $a/J\ll\eta^2$. In particular $k=o(M)$ and $M\asymp\eta J$. By (2), $U\le(S/c)/(1+C\eta)$. Taking $C$ sufficiently large in terms of $`C_0`$ gives

~~~math
                       J+M\le (1-\eta)m.                               \tag{7}
~~~

We will choose $j$ with $[j,j+k)\subseteq[J,J+M)$ so that, for $`u_i=1+\beta^{j+i}`$,

~~~math
     V\mid\prod_{i\lt k}u_i,\qquad \ln|N_{E/\mathbb Q} V|\ge kjh-O(\eta kU),  \tag{8}
~~~

where $V$ is a product of pairwise comaximal factors $`v_i\mid u_i`$ in $L$. All error constants in this construction are independent of $`C_0,C`$ once $`C_0\eta\le1`$. Each $`u_i`$ has log absolute norm at most $mh+a\ln2=o(n)$, so it reduces to a nonzero element.

Here is a uniform estimate for losses in the individual norms. For $\ell\in[J,J+M)$ put

~~~math
       \delta_\ell=\ell h+a\ln2-\ln|N(1+\beta^\ell)|\ge0,
~~~

where $N$ is the field norm in $\mathbb Q(\beta)$. This is the sum of $`\ln(2/|1+w^\ell|)`$ over the conjugates, replacing each conjugate outside the closed disk by its inverse to obtain $w$. For each $w$ omit an index $`\ell_0`$ minimizing $`|1+w^{\ell_0}|`$. For every other $\ell$, with $`r=|\ell-\ell_0|`$,

~~~math
        |1-w^r|\le |1+w^\ell|+|1+w^{\ell_0}|\le2|1+w^\ell|.
~~~

Each $r$ is used at most twice for that conjugate. The sum over $w$ of $`\ln(4/|1-w^r|)`$ is at most $a\ln4+rh$, since $N(1-\beta^r)$ is a nonzero integer. The at most $a$ omitted terms each cost $O(U)$ by the bound $`\delta_\ell\le \ell h+a\ln2`$. Therefore

~~~math
         \sum_{J\le\ell\lt J+M}\delta_\ell
             \ll aU+Ma+M^2h\ll \eta M U .
~~~

Taking disjoint complete intervals of length $k$ gives one with total defect $O(\eta kU)$. Take its start for $j$.

For this interval use the [cyclotomic factor selection in (7)](optimal-coverage-by-reciprocals-of-two-term-binary-sums.md#a-consecutive-interval-of-denominators). Retain in $1+X^{j+i}$ only factors $`\Phi_r`$ with $r>2k$, and write $`v_i`$ for the retained product at $\beta$. The $`v_i L`$ are pairwise comaximal. Indeed a common maximal ideal of residue characteristic $\ell$ would force equal prime-to-$`\ell`$ parts in one index from each product, since the two parts both give the multiplicative order of the reduction of $\beta$. One index would divide the other and the smaller would divide $`2|i-i'|<2k`$. Put $`V=\prod_i v_i`$.

To bound the cost at growing degree use $`\Phi_r(X)\mid X^r-1`$. This gives $`\ln|N(\Phi_r(\beta))|\le rh+a\ln2`$. The total discarded log norm is at most

~~~math
       \sum_{r\le2k}(1+2k/r)(rh+a\ln2)
                    \ll k^2h+ka\ln(2k)\ll \eta^2 kU
~~~

by (6). This proves (8).

## A short relation and a short character

Partition the positions below $Qm$ in every row into $1024$ blocks. The first uses the exponents $s+Q\ell$ for $`0\le s<c`$, $`0\le\ell<m`$. For the others translate all these exponents by $tc$ for $`1\le t<1024`$. Write $`y_\ast=1`$ for the base row. In all $k+1$ rows together, the first block has integer kernel $\mathcal M$ for the map

~~~math
   (a_{s,i,\ell})\longmapsto
                \sum_{s,i,\ell} a_{s,i,\ell} x^s y_i z^\ell\pmod p ,
                \qquad i\in\{\ast,0,\ldots,k-1\}.
~~~

It generates the whole group, and the other blocks have the identical kernel since all the readings have been multiplied by a common nonzero scalar. We claim that every rank-$`r`$ sublattice of the dual $\mathcal M^\vee$ has determinant at least $3^{-r/2}$. Determinants are Euclidean covolumes in the span.

Here are two elementary facts we use. For a lattice $J$ in a Euclidean space and a real number $t>0$, minimize $`\ln\det N-\mathop{\mathrm{rank}}(N)\ln t`$ over its sublattices, including zero with determinant one. Minima exist by discreteness in each exterior power. A minimizer is saturated in $J$. Every rank-$`r`$ orthogonal quotient of the minimizer by a primitive sublattice has determinant at most $t^r$, by comparison with the kernel. If we take the **least** rank at ties then this inequality is strict for $r>0$.

Any rank-$`l`$ lattice with these non-strict quotient bounds has a basis of lengths at most $lt$. Choose a shortest vector in the successive orthogonal projections. It is primitive at each step, and Minkowski's theorem on a cube in the projection space bounds its length by $`\sqrt l\,t`$. Lift it by reducing the earlier Gram–Schmidt components to coefficients of modulus at most $1/2$, in reverse order. The resulting basis has the stated bound.

Suppose the dual claim fails. Use the least-rank minimizer $Z$ in $\mathcal M^\vee$ at $t=1/\sqrt3$. Its objective is negative, so its determinant is less than one. Its short basis contains a nonintegral vector $\mu$ since any independent list of integer vectors has volume at least one. The coordinate bound on $\mu$ is polynomial in $n$ by (2). The dual of the modular kernel consists of integer vectors plus multiples of the coefficient vector divided by $p$, by inclusion and index $p$. Hence for some $`t_0\ne0\bmod p`$,

~~~math
     p\mu_{s,i,\ell}\equiv t_0 x^s y_i z^\ell\pmod p ,
             \qquad p\mu_{s,i,\ell}\in\mathbb Z .                      \tag{9}
~~~

Moreover $Z$ annihilates any sublattice of $\mathcal M$ with quotient bounds $(\sqrt3)^r$. If the pairing has positive rank $r$, quotient both lattices by their pairing kernels, using orthogonal projection. The pairing is unchanged and is integral with nonzero determinant in the resulting bases. Its absolute determinant is at most the product of their volumes, strictly less than one by the two quotient bounds. This is impossible. In particular $\mu$ annihilates every relation of length at most $\sqrt3$, so

~~~math
       \mu_{s,\ast,\ell}=\mu_{s,i,\ell}+\mu_{s,i,\ell+j+i}
                    \quad(\ell+j+i\lt m).                                \tag{10}
~~~

Take $v=\lceil 10a\ln(8n)/h\rceil$. We have $v/m=O(D/S)=O(\eta^2)$ by (6), and $v>a$ eventually. In the lattice $`K_{P,v}`$ of integer polynomials of degree below $v$ divisible by $P$, take a minimizer $N$ at $t=\sqrt3$ in the coefficient norm. By the [shift determinant bounds](../2026-12-21/covering-the-whole-relation-lattice-at-every-fixed-algebraic-unit.md#when-all-fitting-shifts-belong-to-the-minimizer),

~~~math
   \ln\det N+(v-\mathop{\mathrm{rank}}N)\ln\sqrt3
          \le vh+(a/2)\ln v+a\ln\sqrt3<2vh .
~~~

The first bound tests the full shift lattice and uses the Vandermonde matrix and Hadamard. If every member of $N$ were divisible by $P^2$, integer elimination in leading degrees followed by Jensen and Parseval would give $`\ln\det N\ge 2h\mathop{\mathrm{rank}}N`$. Indeed each Gram–Schmidt residual retains a nonzero integral leading coefficient and the factor $P^2$. Since $\ln\sqrt3>2h$ eventually, this contradicts the display. Thus the short basis gives a polynomial

~~~math
          B=P G,\quad \deg B\lt v,\quad G\in\mathbb Z[X],\quad
                  P\nmid G,\quad \|B\|_2\le\sqrt3\,v .               \tag{11}
~~~

Each insertion of $N$ into $v$ consecutive positions of any one row at any one $s$ is isometric and lies in $\mathcal M$, since $P(z)=0$ in the prime field. The annihilation argument applies to each insertion. Thus $\mu$ annihilates every such shift of $B$.

## Keeping the original field in the norm

Put $`D_\beta(X)=B(X)/(X-\beta)=\sum_{r=0}^{v-2}d_r X^r`$ and for $0\le l\le m-v$ form the algebraic integers

~~~math
               L_{s,i}(l)=\sum_{r=0}^{v-2} d_r\,p\mu_{s,i,l+r}\in L,
                     \qquad L_{s,i}=L_{s,i}(0).
~~~

The recurrence is exact. Subtracting $`\beta L_{s,i}(l)`$ from $`L_{s,i}(l+1)`$ gives the pairing with a shift of $B$ times $p$, hence zero. By (7), $j+k\le m-v$ for large inputs. Therefore (10) gives

~~~math
       L_{s,i}(l)=\beta^l L_{s,i},\qquad L_{s,\ast}=u_i L_{s,i}.
                                                                         \tag{12}
~~~

In particular every $`L_{s,\ast}`$ is divisible by $V$ in $L$. For every embedding $\sigma$ of $E$ the coefficients $`\sigma d_r`$ have modulus at most $`v\|B\|_\infty`$. In synthetic division use the leading end if $`|\sigma\beta|\le1`$ and the constant end otherwise. Use (12) at $l=0,m-v$ to get

~~~math
          |\sigma L_{s,\ast}|\le p\,n^{O(1)}
                          \max(1,|\sigma\beta|)^{-(m-v)}.             \tag{13}
~~~

For reduction modulo $p$ the key quantity is $B'(\beta)=P'(\beta)G(\beta)\ne0$. Its log absolute norm is at most $`vh+O(a\ln n)=O(D/c)<b`$ eventually by (11). Thus $B'(z)\ne0$ in the prime field.

Write $`g_0(Y)`$ for the monic minimal polynomial of $\theta$ over $E$ and set

~~~math
       \frac{g_0(Y)}{Y-\theta}=\sum_{s=0}^{c-1} b_sY^s,\qquad
                    \xi=\sum_{s=0}^{c-1} b_s L_{s,\ast}\in O_F ,
~~~

where $`O_F`$ is the ring of integers of $F$. The coefficients are integral since the roots are algebraic integers. For every complex embedding $\tau$ of $F$ we have $`|\tau b_s|\le2\max(1,|\tau\theta|)^c`$. To prove this, label the roots of $Y^Q-\beta$ by $`\theta\zeta_Q^l`$ with a primitive $Q$-th root of unity. The Galois group over $E$ in the splitting field acts by affine maps $l\mapsto ul+w$ modulo $Q$ with $u$ odd. The subgroup with $u\equiv1\bmod4$ has index at most two. Its orbit of zero is an additive subgroup. Indeed if some $w$ is nonzero, choose one of minimum 2-adic valuation. Iterating its map reaches every multiple of $w$, since $1+u+\cdots+u^{r-1}$ has the same 2-adic valuation as $r$ by doubling and the odd case. All other translations lie in that subgroup. If every $w$ is zero the assertion is immediate. Thus the full orbit is one or two cosets of that same additive subgroup. The polynomial $`g_0`$ is a product of at most two binomials of equal degree. Dividing the factor containing $\theta$ by $Y-\theta$ gives the coefficient bound by geometric summation.

The discriminants of the power bases at $\theta,\beta$ have absolute values below $p$ eventually. Hadamard on the Vandermonde gives respective log bounds $d\ln d+2(d-1)H$ and $a\ln a+2(a-1)h$, both $o(n)$. Consequently after extension to $`\overline{\mathbb F}_p`$ the two integer rings modulo $p$ are products of fields with one coordinate per distinct root. Indeed the indices of the power orders are prime to $p$ and their reduced polynomials are separable.

In an $F$ coordinate with $\beta$ reducing to $z'\ne z$, equation (9) gives $`L_{s,\ast}=0`$ there, since the value of $`D_\beta(z)`$ is $B(z)/(z-z')=0$. At $z'=z$ it gives $`t_0 x^s B'(z)`$. The specialization of $`g_0`$ under this $E$ coordinate is common to all extensions and has the root $x$. It divides the specialization of the rational minimal polynomial of $\theta$, so it is separable. Evaluating $`g_0(Y)/(Y-\theta)`$ at $Y=x$ now shows that $\xi$ vanishes at every extension except the marked one $\theta\mapsto x$. At that one its value is $`t_0 B'(z)g_0'(x)\ne0`$.

Thus $\xi\ne0$ and its multiplication matrix has rank one modulo $p$. Its determinant is divisible by $p^{d-1}$, for instance by Smith normal form. Also $V$ divides $\xi$ by (12) and is prime to $p$. Comparing with (13) over all embeddings gives

~~~math
 \begin{aligned}
      (d-1)b+c\ln |N_{E/\mathbb Q} V|
             &\le \ln |N_{F/\mathbb Q}\xi|
             \\ &\le db-c(m-v)h+O(D+cH).
 \end{aligned}
~~~

Since $cvh=O(D)$ and $cH=O(D)$, (6) and (8) imply

~~~math
       b\ge S+ckjh-O(D+\eta ckU)
         \ge b+C_0\eta ckU-O(D+\eta ckU).
~~~

Here $ckU=b-S\asymp n$, and $D\ll\eta^2 n$. The error constants are independent of $`C_0`$. Choosing it large enough gives the contradiction and proves the dual claim.

## Exact coverage and the costs in the original cycle

Use the [binary block lemma (3)](../2026-12-20/binary-coverage-from-blocks-of-ordinary-powers.md#binary-sums-on-disjoint-blocks). Its hypothesis for $1024$ disjoint generating blocks is that every positive rank $r$ dual sublattice in each block has determinant at least $\rho^r$ with $1024\rho^2\ge240$. Our partition has identical kernels and $\rho=1/\sqrt3$ works. Thus binary sums on just these positions cover the prime field, proving the equality in (3).

For any $I$ of size $r\ge1$, multiply the sums for the selected rows and base by $`\prod_{i\in I}(1+x^{Q(j+i)})`$. The resulting lifts in $\mathbb Z[\theta]$ have radii at most

~~~math
             (r+1)n\,2^r\max(1,|\sigma\theta|)^{n+rQ(j+k)} .
~~~

Applying the same packing bound as at the start gives

~~~math
        \ln\left|A+\sum_{i\in I}y_i A\right|
                 \le S+rcU(1+O(\eta)),                               \tag{14}
~~~

since $QjH=cjh=cU(1+O(\eta))$ and $D+ckh=O(\eta^2 cU)$. Taking $r=1$ proves the individual upper bound. The lower estimate for the maximum follows from the inequality after (4).

Write $`B_I=A+\sum_{i\in I}y_i A`$ and $`C_I=\sum_{i\notin I}y_i A`$. The Ruzsa triangle inequality gives $`p|A|\le|B_I+A|\,|A+C_I|`$, since $`B_I+C_I`$ covers the field and $`-C_I`$ is a translate of $`C_I`$. A maximal disjoint family of translates of $A$ from the presentation of $`B_I`$ has size at most $`|B_I|/|A|`$. The corresponding translates of $A-A+A$ cover $`B_I+A`$. This triple sum has size at most $\exp(S+O(D))$ by packing. Hence $`|B_I+A|\le |B_I|\exp(O(D))`$. Applying (14) on the complement gives

~~~math
         \ln|B_I|\ge b-(k-r)cU-O(\eta b)
                              = S+rcU-O(\eta b),
~~~

also when the complement is empty. This completes (4).

The number of rows in (5) still diverges under (1). The proof shows that any sequence satisfying those hypotheses admits these efficient covers. It leaves open whether such a sequence can exist.
