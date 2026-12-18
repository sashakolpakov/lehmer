# Sharp peak bounds on arbitrary masks and the width before saturation

The estimates below concern ordinary binary digits. They bound the largest probability of a single sum, and hence also the number of distinct sums. At the original width all subsets of positions are allowed, with no minimum on the number of retained digits. The main estimate on an arbitrary list of abelian group elements needs no symmetry of the list.

## Statements for a prime cycle

Take an odd prime $p$, $n=\lceil\log_2p\rceil$ and $x\in\mathbb F_p^\times$ of order $r\ge2$. For a finite set $I$ of positions use independent fair bits and put
~~~math
      X_I=\sum_{i\in I}B_ix^i,\qquad
      A_I=-\ln\max_y\Pr(X_I=y),\qquad
      D_I=-\ln\left(\frac1p\sum_{\xi\bmod p}
                          |\mathbb E e^{2\pi i\xi X_I/p}|\right).
~~~
Fourier inversion gives $\ln|\mathop{\rm supp} X_I|\ge A_I\ge D_I$. Integer subscripts $N$ stand for $I=[0,N)\cap\mathbb Z$. Write $H_j$ for the least positive log Mahler measure of an algebraic unit of degree at most $j$, with infinity for an empty class. For small $h>0$ write
~~~math
          L_h=\ln(1/h),\qquad
          \eta(h)=\frac{1+\ln\ln L_h}{L_h}.
~~~
All constants are absolute. Estimates with $1-O(\eta(h))$ are stated for sufficiently small $h$. Any smaller positive parameter may be substituted for a stated lower rate.

**Arbitrary masks.** For $r\ge n$ put $`h=\max\{H_{n-1},(\ln p)/r\}`$. Then simultaneously
~~~math
              \boxed{\displaystyle
       D_I\ge (1-O(\eta(h)))\,|I|h\quad (I\subseteq[0,n)).}             \tag{1}
~~~
For every choice of distinct elements of a multiplicative coset of size $r$, the same bound holds with $h=(\ln p)/r$, even on the entire cycle. The latter result applies as well modulo $p^b$ to a coset of the order-$`r`$ lift when $r\mid p-1$, with $h=b(\ln p)/r$ and Fourier average over that group. The estimate at the full cycle replaces a [Shannon entropy and support lower bound](the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#exact-transfer-over-the-prime-field) with a bound on the absolute Fourier average, including for the thinned list.

**Consecutive positions at any width.** For $1\le N\le r$ put
~~~math
      h=\min\left\{\frac{\ln p}N,
                \ \max\left(H_{\min(n-1,N-1)},\frac{\ln p}r\right)\right\}.
~~~
Then
~~~math
             \boxed{\displaystyle D_N\ge(1-O(\eta(h)))Nh .}            \tag{2}
~~~
In particular if $r\ge N$, $N/\ln p\to\infty$ and $NH_{n-1}\ge\ln p$, the peak is $p^{-1+o(1)}$. The factor in front of $\ln p$ cannot be increased. When the cost $C_v(N)$ defined below is less than $Nv/4$ at $v=\sqrt h$, the proof also gives an alternative between near saturation of the **whole** word and one algebraic unit governing every mask.

**The interval at a slow multiplier.** Suppose $r\ge n$ and $a=A_n/n\to0$. Then $r\ge(1-o(1))\ln p/a$. At a width
~~~math
                    W=(1-o(1))\frac{\ln p}{a}                          \tag{3}
~~~
there is one nontorsion algebraic unit $\alpha$ reducing to $x$ with
~~~math
         \deg\alpha\ll\frac{\ln p}{L_a},\qquad
                     \ln M(\alpha)\le(1+O(\eta(a)))a .
~~~
All the minimizing relation lattices defined below at thresholds up to $\sqrt{L_a}$ agree exactly at $x$ and $\alpha$ on **every** mask in this interval. In particular every integer polynomial of degree below $W$ and coefficient Euclidean norm at most $\exp(\sqrt{L_a})$ vanishes at $x$ modulo $p$ exactly when it vanishes at $\alpha$. Compare the [earlier common interval for lattice profiles](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md). Here the width reaches the upper scale predicted by the entropy per digit and the size of the prime.

## A low threshold for arbitrary lists

Let $z_i$ be an arbitrary finite list in an abelian group, indexed by a set $E$. For $I\subseteq E$ write $\Lambda_I$ for the kernel on $\mathbb Z^I$ of the map $v\mapsto\sum_i v_i z_i$. For $u>0$ set
~~~math
      C_u(I)=\min_{M\subseteq\Lambda_I}
                ((|I|-\mathop{\rm rank}M)u+\ln\det M),
~~~
where $\det$ means Euclidean covolume in the span and $\det 0=1$. Denote the largest-rank minimizing lattice by $M_u(I)$ and its codimension by $k_u(I)$. Define $D_I$ using the absolute characteristic function of the fair binary sum and Haar probability on the character group of the finitely generated subgroup. In particular
~~~math
            D_I=-\ln\int\Phi_I,\qquad
            \Phi_I(\chi)=\prod_{i\in I}|\cos(\pi\theta_i)|,\qquad
            \chi(z_i)=e^{2\pi i\theta_i}.
~~~
Restriction of Haar characters to a subgroup still gives Haar probability, so this agrees with the earlier notation.

**Theorem.** For every sufficiently small $h>0$ and every list,
~~~math
              \boxed{\displaystyle
          D_E\ge (1-O(\eta(h)))\,C_h(E).}                               \tag{4}
~~~
More generally, retain sites independently with probability $\delta\in(0,1]$ to form $I$. Then
~~~math
             \mathbb E D_I\ge C_h(E)
                \left(1-O\left(\eta(h)+\frac{\ln(1/\delta)}{L_h}\right)\right).
                                                                         \tag{5}
~~~
No smallness condition on $C_u(E)/|E|$ at any fixed $u$ is needed. If every nonzero relation lattice on $E$ has log determinant per rank at least $h$, this holds also on all sublists by zero padding. The right side of (4) then gives $(1-O(\eta(h)))h$ per retained position on each deterministic sublist. The cyclic part of (1) now follows from the [full cycle formula (5)](the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#exact-transfer-over-the-prime-field). The natural-width part follows from [the minimum slope estimate (4)](the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#an-ordinary-prime-field-estimate-with-no-totient-condition).

We prove (4)–(5) by keeping the cost at a **variable** threshold throughout the deletion argument. A Gaussian estimate at the final threshold will keep the full codimension term.

### One deletion and its cost

We recall the [variational facts and deletion estimate (4)–(5)](retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#what-deleting-one-coordinate-costs). Any minimizing lattice is primitive in the kernel. Its rank-$`j`$ orthogonal quotients have determinant at most $e^{ju}$ by comparison with their kernels. Every rank-$`j`$ sublattice of the orthogonal projection of $\Lambda_I$ off the largest-rank minimizer has determinant strictly greater than $e^{ju}$ for $j>0$, by lifting and using the tie rule. Consequently any minimizing lattice is contained in the largest-rank minimizer, also after an isometric embedding into another relation lattice at an equal or larger threshold. Indeed projecting off the latter span could only contract an orthogonal quotient of the former. This proves uniqueness and nesting.

At threshold $s<\ln2$ call a coordinate active if some member of $M_s(I)$ uses it. On active coordinates let $p_i$ be the squared length of the projection of the unit vector off its span. The coordinate quotient bound gives $p_i\le1-e^{-2s}$, since the nonzero coordinate image is an integer lattice. The sum of these $p_i$ equals the codimension on the active set. The projected integer coordinate lattice on this set has covolume at least $1/\det M_s(I)$ by completing a basis of the saturation to an integer basis. Hadamard on independent projections gives
~~~math
           \sum_{i\ {\rm active}}p_i
              \le\frac{2\ln\det M_s(I)}{\ln(1/(1-e^{-2s}))}.            \tag{6}
~~~
For $s\le v<\ln2$ write $`d_i(v)=C_v(I)-C_v(I\setminus\{i\})`$. We have $0\le d_i(v)\le v$ and on sites active at $s$,
~~~math
             d_i(v)\le\max\{-\tfrac12\ln(1-p_i),\,2s-v\}\le s .         \tag{7}
~~~
For clarity, put $M=M_v(I)$, $`N=M_v(I\setminus\{i\})`$ padded by zero and $A=M_s(I)$. The quotient of $M$ by $N$ in orthogonal coordinates has rank $j\ge1$ and determinant $e^{d_i(v)+(j-1)v}$. The image of $A$ has rank $\ell\ge1$ and determinant at most $e^{s\ell}$. Its orthogonal complement quotient contributes at most $e^{(j-\ell)v}$ after saturating the image. If $\ell\ge2$ this proves the second term in (7). For $\ell=1$ the kernel on $A$ is the kernel of coordinate $i$, by primitivity and rank. Its quotient has length $1/\sqrt{1-p_i}$ because the coordinate image is $\mathbb Z$ by the bound $e^s<2$. This gives the first term. The trivial estimates follow by padding and intersecting with the deletion hyperplane.

Take $0<v\le\sqrt h$ and $s=v/2$. The total cost of deleting active sites, summing individual costs from the original set, is $O(C_v(I)/L_h)$ by (6)–(7). For any other site let $\rho_i$ be its threshold of first activity, possibly infinite. The finite list of optimizing ranks and the tie rule give activity at any finite first threshold. By (7) or the trivial bound, $d_i(v)\le\min(v,\rho_i)$. If $l_s$ counts inactive sites at $s$, then
~~~math
 \begin{aligned}
     \sum_{i\ {\rm inactive\ at}\ s}(\min(v,\rho_i)-s)
          &\le\int_s^v k_y(I)\,dy=C_v(I)-C_s(I),
                  \\ sl_s&\le 2(C_s(I)-C_{s/2}(I)).
 \end{aligned}
~~~
Indeed $k_y(I)$ is the right derivative of $C_y(I)$ as a function of $y$ and decreases weakly. Therefore
~~~math
      \sum_{i\in I} d_i(v)\le
           \frac{C}{L_h}C_v(I)+2(C_v(I)-C_{v/4}(I)).                   \tag{8}
~~~
The first term uses the cost at that very threshold and on that very list.

### Integrating the estimate

Let $I_z$ retain sites with probability $e^{-z}$, and put $v_j=4^{-j}\sqrt h$. Let $J$ be the largest integer with $v_J\ge h$, so $J\asymp L_h$. Set $f_j(z)=\mathbb E C_{v_j}(I_z)$. Differentiating the finite expectation and using (8) gives
~~~math
      f'_j(z)\ge-(2+C/L_h)f_j(z)+2f_{j+1}(z)\quad(0\le j\lt J).
~~~
Here $f_J(z)\ge0$ and **every** $f_j(0)\ge C_h(E)$ for $j\le J$. Integrating successively from $J-1$ down to zero gives
~~~math
    \mathbb E C_{\sqrt h}(I_z)
          \ge C_h(E)e^{-Cz/L_h}\Pr(\mathop{\rm Pois}(2z)\lt J)
          \ge C_h(E)(1-O(z/L_h)).                                     \tag{9}
~~~
Indeed the iterated integrals supply the terms $(2z)^i/i!$ for $0\le i<J$, and the final bound uses Markov's inequality. No translation of one list into another is involved.

### Keeping the codimension term in the Gaussian estimate

Set $u=\ln\sqrt2$, $q$ a large positive integer and $\sigma=\sqrt q/2$. We claim
~~~math
             -\ln\int\Phi_I^q\ge(1-Ce^{-cq}) C_u(I)                    \tag{10}
~~~
with absolute positive constants. Set $M=M_u(I)$ of rank $l$, $k=|I|-l$ and $\Gamma$ the orthogonal projection of $\Lambda_I$ off $M$. Write $`\Theta_D(s)=\sum_{a\in D}\exp(-\|a\|^2/(2s^2))`$. The [Gaussian majorant and translated-sum inequality](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#choosing-a-sublattice-of-the-kernel) give
~~~math
                \int\Phi_I^q\le
              \frac{\Theta_M(\sigma)\Theta_\Gamma(\sigma)}
                   {\Theta_{\mathbb Z}(\sigma)^{|I|}} .
~~~
Indeed $`|\cos(\pi y)|^q\le e^{-2\pi^2\sigma^2\|y\|_{\mathbb R/\mathbb Z}^2}`$, bounded in turn by the characteristic function of the discrete Gaussian by pairing opposite terms after Poisson summation. Integration selects exactly the integer relations. The Gaussian sum in a translate of $M$ is at most the centered sum.

A lattice is weakly stable if all sublattices have determinant at least one. The variational facts give weak stability of $`\sqrt2 M^*`$ and $\Gamma/\sqrt2$. For the first factor the [relative Gaussian bound (4)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) and Poisson summation give
~~~math
             \ln\frac{\Theta_M(\sigma)}{\Theta_{\mathbb Z}(\sigma)^l}
                   \le -(1-Ce^{-cq})\ln\det M .
~~~
Here $`M^*`$ is spanned over the reals by projections of coordinate vectors, of length at most one. Use the relative estimate there at $1/(2\pi\sigma)$ with fixed lower slope $1/\sqrt2$. Its error coefficient is $O(e^{-cq})$ by the two one-variable exponential bounds in its proof.

For the second factor decompose $\Gamma$ successively into minimum-slope blocks in orthogonal quotients, as in the [projection estimate (6)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#choosing-a-sublattice-of-the-kernel). Each block is $\lambda D$ with $\lambda\ge\sqrt2$ and $D$ weakly stable of determinant one. Indeed remove a sublattice minimizing determinant to the reciprocal rank, then proceed in the orthogonal quotient. Lifting a quotient sublattice together with the removed block shows that the successive minimum slopes cannot decrease. The Gaussian sum is bounded by the product over the blocks by the translated-sum inequality. For a block of rank $b$,
~~~math
   \Theta_{\lambda D}(\sigma)
       \le\Theta_D(\sigma/\sqrt2)
       =(\sqrt{2\pi}\sigma/\sqrt2)^b
                           \Theta_{D^*}(\sqrt2/(2\pi\sigma))
       \le (\sqrt{2\pi}\sigma/\sqrt2)^b\exp(Cb e^{-cq}).
~~~
The dual is weakly stable by the complementary quotient formula, so the last step is the [weakly stable Gaussian estimate (2)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice). Since the total rank is at most $k$ and $\Theta_{\mathbb Z}(\sigma)\ge\sqrt{2\pi}\sigma$, this gives
~~~math
          \ln\frac{\Theta_\Gamma(\sigma)}
                      {\Theta_{\mathbb Z}(\sigma)^k}
                       \le -ku+Cke^{-cq}.
~~~
This proves (10).

Now color the retained sites independently uniformly in $q$ colors, giving classes $J_i$. Hölder gives
~~~math
           D_{I_z}\ge\frac1q\sum_{i=1}^q
                              \left(-\ln\int\Phi_{J_i}^q\right).
~~~
Each class separately has the law of $I_{z+\ln q}$. Use (10), $C_u\ge C_{\sqrt h}$, and (9). Choosing $q=\lceil C_1\ln L_h\rceil$ for a sufficiently large absolute constant and taking $z=\ln(1/\delta)$ proves (5), hence also (4).

## Before saturation in the prime field

For a full consecutive interval write $C_v(N)=C_v([0,N))$ using weights $x^i$. Here are two facts about varying the width.

* $C_v(N)/N$ is nonincreasing. Indeed costs are submodular on masks by using the sum and intersection of two minimizing lattices, with the determinant inequality obtained by orthogonally projecting off the intersection. Common translation preserves the cost since $x\ne0$. Two intervals differing by a shift of one now give concavity in $N$ and $C_v(0)=0$.
* If $C_v(N)<Nv/4$ with $N\ge2$, every position is active at threshold $v$. The first $\lceil N/2\rceil$ sites have cost at most $C_v(N)$ by monotonicity. Their minimizer is nonzero and uses both ends by the isometric inclusion property, since otherwise shifting the lattice towards an unused end contradicts extremality of the first or last used position. Translating this interval across all the positions proves activity. Hence for $0<v<(\ln2)/3$, (6) gives
~~~math
           k=k_v(N)\le\frac{2C_v(N)}{\ln(1/(1-e^{-2v}))}.              \tag{11}
~~~

**Lemma.** Suppose $N\le r$, $0<v<(\ln2)/3$ and $C_v(N)<Nv/4$. If $U\ge v$ and
~~~math
                 C_v(N)+2kU<\ln p ,                                   \tag{12}
~~~
there is a monic irreducible polynomial $P$ of a nontorsion unit $\alpha$, with $P(x)=0\bmod p$, $d=\deg P\le k<N$, and
~~~math
                      \ln M(P)\le C_v(N)/N .                          \tag{13}
~~~
At every threshold through $U$ the costs and minimizing lattices on every subset of these $N$ positions agree at $x$ and $\alpha$.

To prove this, at threshold $U$ the starting cost is at most $C_v(N)+k(U-v)$ and the codimension is at most $k$. At widths $w$ from $N$ to $N+k$ the cost is less than $\ln p$, by padding the original minimizer and (12). Thus each chosen lattice is saturated in the integer lattice. Indeed it is primitive inside the relation kernel, so its index in its saturation divides $p$, whereas its determinant is below $p$. Its codimension is positive for the same reason.

Under a one-step increase in width the new minimizing span contains the old span and its shift. Its dimension thus increases by at least one. The codimensions are nonincreasing and positive, so two adjacent widths have equal codimensions at some $N\le w<N+k$. By the [consecutive-shift argument](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-span-generated-by-consecutive-shifts), the span at $w$ consists of all multiples in that width of a primitive polynomial $G$ of degree the common codimension. Indeed the old span together with its shift grows by exactly one dimension and both end coordinates are used. Saturation gives $G(x)=0\bmod p$.

Choose a primitive positive-leading irreducible factor $P$ of $G$ vanishing modulo $p$ at $x$. Every row of $M_v(N)$ is divisible by $P$ by inclusion. A basis of increasing top positions and Gram–Schmidt show that the log determinant is at least $(N-k)\ln M(P)$. Each residual is divisible over the reals by $P$, with quotient leading coefficient a nonzero integer by Gauss's lemma, and Jensen and Parseval bound its norm below by $M(P)$. Hence $\ln M(P)\le v$ by comparison with the empty lattice. Adding $kv$ gives (13). In particular $P$ is monic with constant term of modulus one since $v<\ln2$.

If $P$ were cyclotomic, the powers through width $N$ of any complex root would be distinct since its order is a multiple of $r$. The [cycle bound (2)](the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) would put the log determinant per rank of $M_v(N)$ above $(\ln2)/3$, a contradiction. Thus $\alpha$ is nontorsion. Every modular minimizer on any mask at any threshold through $U$ lies in the shift lattice at $w$ by isometric inclusion, hence vanishes at $\alpha$. Conversely every relation at $\alpha$ vanishes modulo $p$ at $x$. This proves the lemma.

### All consecutive widths

For (2) we may actually take any small $h$ at most the stated expression. Use $v=\sqrt h$ and $C=C_v(N)$. By (4), $D_N\ge (1-O(\eta(h)))C$. If $C\ge Nv/4$ this suffices. Otherwise $N\ge2$ and (11) gives $k\ll C/L_h$. If (12) fails at $U=v$, then
~~~math
               C\ge(1-O(v/L_h))\ln p
                       \ge (1-O(v/L_h))Nh ,
~~~
as needed. In the other case $C<\ln p$ and $k\ll(\ln p)/L_h<n$ for sufficiently small $h$. The lemma gives
~~~math
               C/N\ge H_{\min(n-1,N-1)} .
~~~
Also $`C/N\ge\min\{v,(\ln p)/r\}`$ by zero padding into the full cycle and the exact minimum slope there. Together these give $C/N\ge h$.

In this last case all masks $I$ in the same interval satisfy $D_I\ge(1-O(\eta(h)))|I|h$. Indeed all minimizing rows at threshold $v$ vanish at $\alpha$, so the same echelon argument gives $`C_v(I)\ge |I|\min\{v,H_{\min(n-1,N-1)}\}`$. Use the cycle bound as well and then (4). The alternative when (12) fails concerns the full word.

### The interval determined by the original peak

For (3) take $v=\sqrt a$, $U=\sqrt{L_a}$. By (4), for all $N\ge n$,
~~~math
             \frac{C_v(N)}N\le\frac{C_v(n)}n
                      \le (1+O(\eta(a)))a .                           \tag{14}
~~~
The full-cycle slope bound at $N=r$ gives $r\ge(1-O(\eta(a)))\ln p/a$ since $v/a\to\infty$. Choose
~~~math
            W=\left\lfloor(1-C_0/\sqrt{L_a})\frac{\ln p}{a}
                                                                  \right\rfloor
~~~
for a large absolute $C_0$. Then $n\le W\le r$, $C_v(W)<Wv/4$, and $k_v(W)\ll\ln p/L_a$ by (11). Consequently (14) gives (12) at $W$, because $\eta(a)=o(1/\sqrt{L_a})$. Apply the lemma to get the asserted degree, log measure and all mask identities. Finally a relation with Euclidean norm at most $e^U$ must lie in the largest minimizer at threshold $U$, since its projection off that lattice would otherwise have length strictly greater than $e^U$. This proves the short-relation assertion.

These results still allow the rate at the original $n$ positions to tend to zero when the order divided by $n$ grows and $H_{n-1}$ tends to zero. An absolute positive rate there remains open.
