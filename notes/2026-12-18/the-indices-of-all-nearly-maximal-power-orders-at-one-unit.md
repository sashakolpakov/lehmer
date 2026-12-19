# The indices of all nearly maximal power orders at one unit

Take an odd prime $p$, put $n=\lceil\log_2p\rceil$ and let $x$ have multiplicative order at least $n$ modulo $p$. Write

~~~math
 \begin{aligned}
   U_j(y)&=\left\{\sum_{i=0}^{j-1}b_i y^i\bmod p:\ b_i\in\{0,1\}\right\},
   & Y_q&=|U_n(x^q)|,\qquad S=\ln Y_1,
   \\ a&=S/n,\qquad L=\ln(1/a),
   & \delta_q&=S-\frac{\ln Y_q}{q},\qquad
     \mathcal J=\{q\ge2:\delta_q\le aS\}.
 \end{aligned}
~~~

The strides $q$ are positive integers. Padding the stride word by zeros and cutting it into $q$ blocks gives $\delta_q\ge0$.

**Theorem.** Suppose $a$ is sufficiently small and $\mathcal J$ is nonempty. Put $\delta_{\ast}=\min_{q\in\mathcal J}\delta_q$. There is **one** nontorsion algebraic unit $\alpha$ reducing to $x$, of degree $d\ll\delta_{\ast}/L$ and log Mahler measure $O(a)$, for which simultaneously

~~~math
 \boxed{\displaystyle
  [\mathbb Q(\alpha^q):\mathbb Q]=d,\qquad
  \ln[\mathbb Z[\alpha]:\mathbb Z[\alpha^q]]\ll\delta_q
                           \qquad(q\in\mathcal J).}                      \tag{1}
~~~

The bound for each power uses its own deficit. All implicit constants are absolute. The indices are additive indices of orders. In particular, for the [Abel value](one-abel-value-at-a-prescribed-ordinary-binary-growth-rate.md) at $1/2$,

~~~math
 S\epsilon=\sum_{q\ge2}\frac{q\delta_q}{2^{q+1}}
      \gg\sum_{q\in\mathcal J}\frac{q}{2^q}
                   \ln[\mathbb Z[\alpha]:\mathbb Z[\alpha^q]].          \tag{2}
~~~

For example, if $1/2\le B^2 a\le1$ and $\epsilon\lt e^{-2B}$ for large $B$, the same $\alpha$ works for every $2\le q\le 2B$, since $\delta_q/S\le 2^{q+1}e^{-2B}/q$ there.

The [square-index argument](the-index-of-the-square-order-from-two-ordinary-binary-counts.md) uses a single chain of odd coordinates. Here the quotient has $q-1$ chains. We control the cost of all of them at once, including when the quotient has a free part. We also give a version retaining almost all of the measure for an initial interval of strides.

## One width for every threshold

Write $f(j)=\ln|U_j(x)|$. The [two-block estimate (6a) and its divisor consequence](what-nearly-maximal-binary-growth-at-a-stride-forces-at-the-original-multiplier.md#a-bound-down-to-stride-two) give

~~~math
 \begin{aligned}
       f(j)&\le aj+11\delta_q\qquad (j\le n),
       \\ \ln|U_m(x^q)|&\ge aqm-13\delta_q qm/n\qquad(qm\le n).
 \end{aligned}                                                        \tag{3}
~~~

Consequently $\delta_q\ge(\ln2-a)/11$ by taking $j=1$. Every $q\in\mathcal J$ satisfies $q\le\ln p/((1-a)S)\le 1/a$ for small $a$.

For a lattice $\Lambda$ in $j$ coordinates use the Euclidean covolume and put

~~~math
 b_t(\Lambda)=\min_{M\subseteq\Lambda}
        \big((j-\mathrm{rank}\,M)t+\ln\det M\big),
 \qquad k_t(\Lambda)=j-\mathrm{rank}\,M_t,
~~~

where $M_t$ is the minimizer of greatest rank. For the modular relation kernel on $1,x,\ldots,x^{j-1}$ abbreviate these by $b_t(j),k_t(j)$. We use $u=\ln\sqrt2$ and the [binary lattice comparison (1)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md), which gives $b_u(\Lambda)\le48F$ for the relation kernel of any list of steps with binary log support $F$.

Fix $q\in\mathcal J$ temporarily, and put

~~~math
       \delta=\delta_q,\qquad T=\ln(S/\delta),\qquad
       t=t_q=\ln(n/\delta)=L+T,\qquad J=1+\ln T+T/L .
~~~

In particular $T\ge L$. At $r=\lceil\delta/a\rceil$ we have $f(r)\ll\delta$, so the [codimension estimate (4)](the-size-of-the-binary-support-and-derivatives-at-proportional-widths.md#an-asymptotic-for-log-support) yields $k_u(r)\ll\delta/L$. The minimizer there is nonzero. The [inclusions under padding and increase of threshold](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) give

~~~math
             k_t(j)\le k_u(j)\ll\delta/L\qquad(j\ge r).                 \tag{4}
~~~

We will use the more precise cost bound

~~~math
             b_t(j)\le aj+O(\delta J)\qquad(r\le j\le n).               \tag{5}
~~~

For an integer $b\ge1$, let $bU$ denote the sum of $b$ copies of $U$. At $U=U_n(x)$ the [dilation bound (6) and the two-block estimate](what-nearly-maximal-binary-growth-at-a-stride-forces-at-the-original-multiplier.md#small-sums-of-copies-of-the-whole-support) give

~~~math
      \ln|bU|\le S+O(\delta\ln(2b)),\qquad
      \ln|U_{2n}(x)|\ge 2S-3\delta .
~~~

For shorter widths consider the sum map on $bU_j(x)\times x^j U_{n-j}(x)$. Multiplication by $x^{n-j}$ embeds the domain into $Z=bU\times x^n U$. Translate any scaled fiber by one representative over each sum attained on $Z$. The translates are disjoint in $Z+Z$, and the image of $Z$ contains $U_{2n}(x)$. Thus each fiber has size at most $`|2bU|\,|2U|/|U_{2n}(x)|`$. The original image lies in $bU$, and $f(n-j)\ge S-f(j)$. It follows that

~~~math
                 \ln|bU_j(x)|\le f(j)+O(\delta\ln(2b)).
~~~

Take $b=\lceil C_0T\rceil$ with $C_0$ sufficiently large. Fourier inversion for $b$ independent copies of the fair sum and the [Gaussian bound (10)](sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#keeping-the-codimension-term-in-the-gaussian-estimate) give $\ln|bU_j(x)|\ge(1-O(e^{-T}))b_u(j)$. Since $Se^{-T}=\delta$, testing the $u$-minimizer at $t$ and applying (3) and (4) proves (5).

Fix an absolute $c\in(0,1/4)$ to be chosen small below. All the thresholds apply between $\lceil cn\rceil$ and $\lfloor 2cn\rfloor$ since $r\le an+1$. By (5) the costs are $O(S)\lt \ln p$, since $e^{-T}J=o(1)$ uniformly for $T\ge L$. The minimizing lattices are therefore saturated in the ambient integer lattice. For each threshold its codimension decreases weakly in the width by padding. By (4), the number of steps where **any** of the codimensions drops is

~~~math
           \ll\sum_{q\in\mathcal J}\delta_q/L\le S/L=o(n).
~~~

Choose one width $w$ where every codimension agrees with its value at $w+1$. The [consecutive shifts lemma](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) identifies the minimizing lattice at $w,t_q$ with all integer multiples fitting in width $w$ of a primitive polynomial $Q_q$ of degree $D=k_t(w)$, with positive leading coefficient, nonzero constant term and $Q_q(x)=0\bmod p$.

Write $H(F)=\ln M(F)$ and put $Q=Q_q$. Each orthogonalized shift of $Q$ has length at least $M(Q)$ by Jensen and Parseval. Thus $(w-D)H(Q)\le b_t(w)\ll S$, so $H(Q)\ll_c a$. Both extreme coefficients have absolute value one. In fact

~~~math
                  |S-nH(Q)|\ll\delta J .                              \tag{6}
~~~

Here are the details of the [short to full width comparison](the-index-of-the-square-order-from-two-ordinary-binary-counts.md#measuring-this-polynomial-using-the-full-width). Write $E(i)$ for the log volume of the first $i$ shifts of $Q$ minus $iH(Q)$, and $V=S-nH(Q)$. By (5),

~~~math
             0\le E(w-D)\le (w/n)V+O(\delta J)
~~~

since $t>H(Q)$. The [projected cube bound (5)](the-size-of-the-binary-support-and-derivatives-at-proportional-widths.md#an-asymptotic-for-log-support) using all shifts of $Q$ in width $n$ gives

~~~math
       V\le E(n-D)+D\ln2+\tfrac12\ln\binom nD=E(n-D)+O(\delta J),
~~~

where $D\ln(n/D)\le Dt+\delta/\mathrm e$. By the [Gram comparison after (2)](the-gram-increments-of-every-factor-from-one-short-block.md) we have $E(n-D)\le C(1+\ln(2/c))(E(w-D)+D)$ with absolute $C$. Choose $c$ so that $2cC(1+\ln(2/c))<1/2$. Substitution proves (6).

At this same $w$, the inclusions of minimizing lattices show that the polynomial $Q_{\ast}$ at the largest threshold divides every $Q_q$. We have $\deg Q_{\ast}\ll\delta_{\ast}/L$. Choose an irreducible factor $P$ of $Q_{\ast}$ with $P(x)=0\bmod p$. It is noncyclotomic. Otherwise its order is at least $n$, so all shifts of $Q_{\ast}$ in width $w$ are relations among distinct roots of unity. The [cycle determinant bound (2)](the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) then costs at least $(\ln 2)/3$ per rank, contradicting (5). A root $\alpha$ of $P$ is our common unit.

## The quotient by the stride positions

Continue to fix $q\in\mathcal J$. Write $M$ for the minimizing lattice at $w,t_q$ and let $N$ be its coordinate projection onto the positions not divisible by $q$. Put $A=\mathbb Z[X]/(Q)$ and $\theta=X\bmod Q$. The quotient of the coordinate lattice by $M$ is $A$ additively. Since $qD\ll q\delta/L=o(n)$, every residue class modulo $q$ has at least $D$ positions in the word. The multiples of $q$ span $B=\mathbb Z[\theta^q]$ by Cayley–Hamilton applied to multiplication by $\theta^q$. Consequently the quotient presented by $N$ is

~~~math
                       G=A/B.
~~~

We use this as an additive group. Multiplication by $\theta^q$ acts invertibly on it, since $\theta$ and $\theta^q$ are units in their respective orders.

The binary log support $F$ in $G$ on the remaining positions satisfies

~~~math
                       F\ll\delta.                                    \tag{7}
~~~

Indeed the full binary log support in $A$ is at most $f(w)+O(\delta)$. To see this, project orthogonally off the span of $M$ and scale the projected modular kernel by $e^{-t}$. All positive rank sublattices now have covolume at least one by minimality. Subtracting one representative per modular fiber places its scaled projected differences in a ball of radius $\sqrt n e^{-t}$. The [weakly stable Gaussian bound (2)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) at parameter $e^{-t/2}$ bounds the log number of such points by

~~~math
                   ne^{-t}/2-n\ln(1-e^{-c_1e^t})\ll\delta
~~~

for an absolute $c_1>0$. Projections distinguish outputs in $A$ by saturation. On the other hand, the binary log support from the multiples of $q$ alone in $A$ is at least $\ln|U_{\lceil w/q\rceil}(x^q)|\ge aw-O(\delta)$ by (3). Translations of this latter support by one representative per binary output in $G$ are disjoint in $A$. This proves (7).

We can already exclude any collision under $q$-th powers involving a root of $P$. Otherwise a root of $P$ and its product by some nontrivial $q$-th root of unity are roots of $Q$. Send that root of $P$ to $x$ and extend the reduction to the ring of integers of a splitting field containing the roots of unity, by lying over. The residue field embeds in an algebraic closure of $\mathbb F_p$. The root of unity reduces to some $\zeta\ne1$ since $q\lt p$. The difference of evaluations at $x$ and $x\zeta$ descends to $G$. On positions congruent to one modulo $q$ its image includes

~~~math
                   x(1-\zeta)U_{\lfloor w/q\rfloor}(x^q).
~~~

The log size is $\gg S$ by (3) and $q=o(n)$, contradicting (7). Here $q=o(n)$ follows from $q\le 1/a$ and $S\to\infty$, the latter also following from $\delta_q\gg1$ and $\delta_q\le aS$. This proves the degree assertion in (1).

## A cost bound independent of the number of chains

We claim

~~~math
          t\,\mathrm{codim}(N)+\ln\det N=b_t(N)\ll\delta.               \tag{8}
~~~

First, $N$ minimizes among its sublattices. For a primitive sublattice $N'\subseteq N$, let $M'$ be its preimage in $M$. The rank losses are equal and $\det N/\det N'\le\det M/\det M'$ since the map of orthogonal quotients is a contraction. Comparing $M$ with $M'$ proves the claim about minimality. Saturating inside $N$ can only improve a competing cost.

By (7) and the binary lattice comparison, $b_u(N)\ll\delta$. To control the change of threshold, split the coordinates into their $q-1$ residue classes. Each class is an orbit under multiplication by $\theta^q$ in $G$, of length at least $\lfloor w/q\rfloor$ and log support at most $F$. By the [coordinate projection estimate (4)](the-size-of-the-binary-support-and-derivatives-at-proportional-widths.md#an-asymptotic-for-log-support), every coordinate has squared projected length $O(q\delta/n)$ off the span of its own class's $u$-minimizer. A class with zero log support gives zero projected lengths. By isometric inclusion of each class minimizer into the full $u$-minimizer for $N$, the same upper bound holds off the latter span.

Let $k=k_u(N)$. Any $k$ independent projected coordinate vectors generate a lattice of covolume at least the reciprocal determinant of the $u$-minimizer, by completing a basis of its saturation. Hadamard and $b_u(N)\ll\delta$ give

~~~math
             k\ln(n/(q\delta))\ll\delta .
~~~

In fact $q\le1/a$ and $t\ge2L$ imply $\ln(n/(q\delta))\ge t/2$. Testing the $u$-minimizer at $t$ proves (8). In particular,

~~~math
                    \ln|\mathrm{Tor}(G)|\le\ln\det N\ll\delta,           \tag{9}
~~~

since torsion order is the index of $N$ in its saturation.

## Retaining a finite index in the presence of repeated roots

For a monic polynomial $C$ with nonzero roots let $C_{[q]}$ be the polynomial on their $q$-th powers, taking the maximum multiplicity in each fiber. The empty product is one. For integral $C$ this is monic integral by Galois invariance. The substitution $X\mapsto X^q$ preserves vanishing orders at nonzero roots, so for integral $U$,

~~~math
                    C\mid U(X^q)\quad\Longleftrightarrow\quad C_{[q]}\mid U.
~~~

In each fiber of the roots of $Q$ under $q$-th powers, list the multiplicities as $m_1\ge m_2\ge\cdots$, taking $m_2=0$ in a singleton. Keep $m_1-m_2$ copies of the leading root, keeping none in a tie. This defines a monic integral factor $R_q$ of $Q$ by Galois invariance. Write $Q=R_q C$. By the rotation exclusion, $R_q$ contains the full power of $P$ in $Q$. Define

~~~math
                  V(X)=C_{[q]}(X^q)/C(X)\in\mathbb Z[X].
~~~

At every root of $R_q$ both numerator and denominator have multiplicity $m_2$, so $V$ is coprime to $R_q$.

Let $z$ be the class of $X$ modulo $R_q$. The image of $C(\theta)A$ in $G$ is isomorphic, as an additive group, to

~~~math
                     \mathbb Z[z]/\big(V(z)\mathbb Z[z^q]\big).         \tag{10}
~~~

Indeed multiplication by $C$ identifies $\mathbb Z[z]$ with $C(\theta)A$ by cancellation in $\mathbb Z[X]$. Its intersection with $B$ is $C_{[q]}(\theta^q)B$ by the substitution criterion. Dividing by $C$ gives (10), including the case $C=1$.

Distinct roots of $R_q$ have distinct $q$-th powers, so $\deg (R_q)_{[q]}=\deg R_q$. Thus $\mathbb Z[z^q]$ has full rank in $\mathbb Z[z]$, including for repeated roots. Multiplication by $V(z)$ on the latter order has nonzero integral determinant. The finite subgroup (10) therefore has order at least $[\mathbb Z[z]:\mathbb Z[z^q]]$. In particular, using (9) and reducing further modulo $P$,

~~~math
      \ln[\mathbb Z[\alpha]:\mathbb Z[\alpha^q]]
              \le\ln[\mathbb Z[z]:\mathbb Z[z^q]]\ll\delta_q.           \tag{11}
~~~

This proves (1) and (2).

## How much measure survives simultaneously

One can also keep a common polynomial, with quantitative control of its log measure. For any nonempty subset $\mathcal I$ of $\mathcal J$ put

~~~math
 R=\gcd\big(Q_{\ast},(R_q)_{q\in\mathcal I}\big),\qquad
 T_{\ast}=\ln(S/\delta_{\ast}),\qquad J_{\ast}=1+\ln T_{\ast}+T_{\ast}/L.
~~~

It contains $P$ and has degree $O(\delta_{\ast}/L)$. For the class $y$ of $X$ modulo $R$, the quotient map in (11) gives $\ln[\mathbb Z[y]:\mathbb Z[y^q]]\ll\delta_q$ for each $q\in\mathcal I$. We claim

~~~math
                 |nH(R)-S|
                    \ll\delta_{\ast} J_{\ast}+\sum_{q\in\mathcal I}\delta_q .      \tag{12}
~~~

Fix $q$ and use $G,A,B,Q,C$ as above. On $G\otimes\mathbb Q$ let $W$ be multiplication by $\theta^q$. The characteristic polynomial on $A\otimes\mathbb Q$ has every powered root with the **sum** of the multiplicities in its fiber, by triangularizing multiplication by $\theta$ over $\mathbb C$. On $B\otimes\mathbb Q$ the characteristic polynomial is $Q_{[q]}$ by the substitution criterion and the cyclic vector one. Consequently

~~~math
 H(\mathrm{char}_W)=qH(Q)-H(Q_{[q]})\ge \tfrac q2 H(C).
~~~

Indeed in each fiber the quotient retains $m_2+m_3+\cdots$ copies of the powered root, while $C$ contains $2m_2+m_3+\cdots$ copies of original roots of that same modulus before powering.

Filter $G\otimes\mathbb Q$ by successively adjoining the rational $W$-orbits of the classes of $\theta^j$ for $1\le j\lt q$. The last space is the full quotient because these orbits together with $B$ span $A$. The successive quotients are cyclic with monic characteristic polynomials $F_j$, taking $F_j=1$ for a zero quotient. They are integral by Gauss's lemma since their product is $\mathrm{char}_W$. On the $j$-th quotient the first $m=\lfloor w/q\rfloor$ terms of the corresponding orbit have binary log support at least

~~~math
                       \frac m{48}\min(u,H(F_j)).
~~~

In fact each integer relation polynomial is a multiple of $F_j$. In any rank-$`h`$ sublattice of these relations take an integer basis in echelon form with strictly increasing highest degrees. Each Gram–Schmidt residual is a real multiple of $F_j$ with leading coefficient a nonzero integer, so Jensen and Parseval give log length at least $H(F_j)$. This bounds $b_u$ below by $m\min(u,H(F_j))$, giving the claim by the binary comparison.

The sizes of the successive binary supports multiply as a lower bound on the full support. At each step distinct outputs in the new quotient give disjoint translates of the preceding support in the rational space. The original support in $G$ is at least as large as its rational image. Since $H(F_j)\le qH(Q)=O(1)$ by $q\le1/a$, (7) now gives

~~~math
          \delta_q\gg m\sum_j H(F_j)=m H(\mathrm{char}_W)
                                  \gg nH(C).
~~~

Finally $Q_{\ast}/R$ divides the product of $Q_q/R_q$ over $q\in\mathcal I$ since $Q_{\ast}$ divides each $Q_q$. Add log measures and apply (6) at the largest threshold to obtain (12).

For the example following (2), take $`\mathcal I=\{2,\ldots,\lfloor 2B\rfloor\}`$. The sum of the deficits is $O(S e^{-(2-2\ln2)B}/B)$ by the geometric weights. Also $\delta_{\ast} J_{\ast}\ll S B e^{-2B}$ using $\delta_{\ast}\le\delta_2\le4 S e^{-2B}$. Thus $H(R)/a$ differs from one by $O(e^{-(2-2\ln2)B}/B)$. The polynomial may be reducible. This estimate for the full product need not hold for its marked factor $P$.

The proportional saving in the Abel test remains open. At a fixed unit and a fixed list of degree-preserving strides the indices in (2) stay fixed as the word length grows. The lower bound alone therefore supplies no positive fraction of $S$ uniformly in the length.
