# Exact lattice profiles on every mask of a long prime-field word

Let $p$ be prime, $n=\lceil\log_2p\rceil$ and $x\in\mathbb F_p^\times$ of order at least $n$. For a finite set $I$ of nonnegative integers and a nonzero field element $z$ write

~~~math
 \begin{aligned}
     \Lambda_I(z)&=\left\{a\in\mathbb Z^I:\sum_{i\in I}a_i z^i=0\right\},
     \\ B_I(z,t)&=\min_{M\subseteq\Lambda_I(z)}
        \big((|I|-\mathop{\mathrm{rank}}M)t+\ln\det M\big)\qquad(t\ge0).
 \end{aligned}
~~~

The minimum runs over sublattices, with covolume in their real span and $\det 0=1$. Write $A_I(z)$ for the negative logarithm of the largest atom of the sum of the $z^i$ with independent fair binary coefficients, and $S_I(z)$ for the logarithm of its support size. A positive integer subscript $w$ stands for $[0,w)\cap\mathbb Z$. Set $u=\ln\sqrt2$. By the [comparison in any abelian group, (1)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md),

~~~math
           A_I(z)\le S_I(z)\le 2 B_I(z,u)\le96 A_I(z).                  \tag{1}
~~~

In particular $b=B_n(x,u)/n$ is small precisely when the ordinary growth rate at the original multiplier is small. We have $b\ge u/n$, since any full rank sublattice of the evaluation kernel has determinant at least $p$.

**Theorem.** For all sufficiently large primes and all sufficiently small $b$, with absolute cutoffs, put

~~~math
          L=\ln(1/b),\qquad W=\lfloor n/(256b)\rfloor,
                              \qquad T=L/(256b).
~~~

There exists a nontorsion algebraic unit $\alpha$ reducing to $x$ such that

~~~math
        B_I(x,t)=B_I(\alpha,t)\qquad
               (I\subseteq[0,W)\cap\mathbb Z,\quad 0\le t\le T).        \tag{2}
~~~

The sets of minimizing sublattices are identical. In particular any integer polynomial $F$ of degree less than $W$ and coefficient two-norm at most $e^T$ satisfies

~~~math
                    F(x)=0\pmod p\quad\Longleftrightarrow\quad
                            F(\alpha)=0 .                              \tag{3}
~~~

Writing $H(\alpha)$ for the log Mahler measure and $d$ for the degree gives

~~~math
        H(\alpha)\le b,\qquad d\ll n b^{5/4}L^{-3/4}.                    \tag{4}
~~~

If $d\ln n\le n/64$, both (2) and (3) hold with $T$ enlarged to $\max(T,n/(64d))$. In that case the entire binary partition at width $W$ is preserved.

The same $\alpha$ gives the following bound on every power reading in this interval. Let $h_n$ be the minimum positive log Mahler measure among algebraic units of degree at most $n$. For positive integers $q$ and finite masks $I$ with $qI\subseteq[0,W)$,

~~~math
     A_I(x^q)\ge\frac{|I|}{48}\min\{u,H(\alpha^q)\}
       \ge\frac{|I|}{48}\min\{u,qh_n\}\quad\text{if }\gcd(q,d)=1.       \tag{5}
~~~

The first inequality holds without the coprimality assumption. For prime strides, the last bound can fail only at primes whose product divides $d$. The masks may also be shifted as long as one translate of $qI$ fits in the interval, since a common shift rescales the sum. In particular, all full-width readings with $q(n-1)<W$ are tested together. Compared with the [earlier simultaneous lift](../2026-12-17/a-common-lift-for-full-width-binary-words-at-many-powers.md), (5) incurs no additive error in the rate and treats an interval of length proportional to $n/b$.

## The minimizing spans

For each width and threshold choose a minimizer of largest rank. A minimizer exists by discreteness of the squared covolumes at each rank. Every minimizer $M$ is primitive in the kernel lattice $\Lambda$, since passing to its saturation there does not change the rank. Write $V$ for its real span. Every rank-$`j`$ orthogonal quotient of $M$ by a primitive sublattice has determinant at most $e^{tj}$ by comparison of $M$ with that sublattice. Conversely, if $M$ is chosen of largest rank, every positive rank-$`j`$ sublattice of the projection of $\Lambda$ off $V$ has determinant strictly larger than $e^{tj}$. Lift that sublattice, include $M$ and use the tie rule. These are the [variational lattice inequalities](the-resultant-contribution-of-each-root-of-unity-twist.md#extracting-a-polynomial-on-an-interval-of-widths).

Consequently under any linear isometry carrying one kernel lattice into another, the image of **any** minimizing lattice at threshold $t$ is in the largest-rank minimizing lattice at any threshold $t'\ge t$ in the second kernel. Otherwise projection off the second span would give a positive rank-$`j`$ sublattice with determinant greater than $e^{t'j}$. The projection factors through a contraction on a rank-$`j`$ orthogonal quotient of the first lattice, giving determinant at most $e^{tj}$. Primitivity in the second kernel then gives the inclusion. This also proves uniqueness of the largest-rank minimizer.

At fixed $t$, let $V_w$ denote the chosen span for the first $w$ powers of $x$ and $k_w=w-\dim V_w$. The embeddings by $1$ and $X$ take $V_w$ into $V_{w+1}$. Thus once $V_w\ne0$, its dimension increases by at least one at each step by comparison of highest degrees. In particular $k_w$ decreases weakly. A nonzero $V_w$ uses both end coordinates. For example if all constant coefficients vanished, division by $X$ would send the minimizing lattice isometrically back into the kernel, since $x\ne0$. The same quotient argument applied to this isometry on the minimizing span would place the image back in $V_w$, contradicting the least nonzero position. Multiplication by $X$ handles the other end.

Suppose $V_w\ne0$ and $k_w=k_{w+1}$. Then $V_w+XV_w$ has dimension exactly $\dim V_w+1$, so

~~~math
                   V_w=G\,\mathbb R[X]_{\lt w-k_w}
~~~

for a primitive integer polynomial $G$ of degree $k_w$ with $G(0)\ne0$. Indeed for dimension greater than one, the elements whose shifts stay in the span form a rational subspace of codimension one. That subspace and its shift span $V_w$ by the highest-degree argument. Induct starting from a rational line, then use both end coordinates to get the degree and constant term.

Whenever $B_w(x,t)<\ln p$, the minimizing lattice is saturated in $\mathbb Z^w$. Its saturation index divides $p$, since the kernel has index $p$ and the lattice is primitive in the kernel. The index is at most the lattice determinant, which is less than $p$. Thus in the preceding situation the lattice is the integer span of the $w-k_w$ consecutive shifts of $G$ by Gauss's lemma. In particular $G(x)=0\bmod p$.

## A bound for the slope at the original width

First work at threshold $u$. The function $B_w(x,u)$ increases weakly with $w$. Indeed intersect a minimizer at width $w+1$ with the hyperplane given by vanishing last coordinate. If the rank drops by one, the orthogonal quotient has length at least one by the nonzero integer in that coordinate, and otherwise the codimension at the shorter width drops by one. In both cases the shorter objective is no larger.

Throughout $\lceil n/2\rceil\le w\le n$ we have $B_w(x,u)\le nb<\ln p$, so $1\le k_w\le nb/u$. For small enough $b$ all spans are nonzero and there is equality of successive codimensions somewhere before $n$. At such a width $w$ put $k=k_w$ and use the polynomial $G$ from the previous section. We claim

~~~math
              \ln\det M_w\ge\tfrac k2\ln\lfloor w/k\rfloor .           \tag{6}
~~~

To see this, project the coordinate lattice orthogonally off $V_w$. This projected lattice has determinant $1/\det M_w$ by completion of a basis of the saturated lattice $M_w$. Each consecutive block of $k$ projected coordinate vectors is linearly independent. A dependence would give a polynomial $X^a F$ in the span with $\deg F<k$, impossible since $G(0)\ne0$. Thus each block has absolute determinant at least $1/\det M_w$ in orthonormal coordinates. The sum of the outer products of all projected vectors is the identity. Apply concavity of log determinant to the positive definite sums for $\lfloor w/k\rfloor$ disjoint blocks. Their average is at most $I_k/\lfloor w/k\rfloor$ in positive semidefinite order. This proves (6).

Since $k\le nb/u$ and $w\ge n/2$, for all sufficiently small $b$ we have $\ln\lfloor w/k\rfloor\ge L/2$. We get

~~~math
                   k_m\le k\le 4nb/L\qquad(m\ge n).                   \tag{7}
~~~

This bound controls the increase in the objective when its parameter is raised. For fixed $m$, the profile $B_m(x,t)$ is the minimum of at most $m+1$ affine functions, one per rank. The chosen codimension at $u$ is its right derivative there.

## Raising the threshold throughout a longer interval

The objective is subadditive in the width. Indeed take a direct sum of minimizing lattices on disjoint consecutive blocks. Each embeds into the full kernel and their covolumes multiply. Thus for $W\le m\le2W$, with $b$ small enough that $W\ge n$ and $T\ge u$, (7) gives

~~~math
 \begin{aligned}
       B_m(x,T)&\le B_m(x,u)+(T-u)k_m
       \\ &\le\lceil m/n\rceil nb + 4nbT/L
              \le (6/256+b)n<\ln p .
 \end{aligned}                                                         \tag{8}
~~~

At threshold $T$ the chosen codimensions are at most the right side of (7) by nesting. They are positive by (8). They decrease weakly with $m$, so again there is some $W\le m<2W$ at which successive codimensions agree. We obtain a primitive $G$ with $G(x)=0\bmod p$ whose first shifts span the chosen lattice at $m$.

Choose a primitive irreducible factor of $G$ vanishing at $x$ modulo $p$, and let $\alpha$ be a root. Evaluation at $x$ defines a map $\mathbb Z[\alpha]\to\mathbb F_p$ by Gauss's lemma. For any $I$ from (2), padding by zeros embeds the corresponding modular kernel into the one at width $m$. By the isometric inclusion proved above every minimizing lattice at any $0\le t\le T$ maps into the chosen one at $m$. Its elements therefore vanish at $\alpha$. Conversely every relation at $\alpha$ vanishes at $x$. Comparing the two objectives proves (2) and equality of their sets of minimizers.

A nonzero vector generating a line of determinant at most $e^T$ in the modular kernel must belong to the chosen lattice at $m$. Otherwise its projection would generate a rank-one lattice of determinant both greater than $e^T$ and at most $e^T$. This proves (3).

By (1) and (2), $S_n(\alpha)\le2nb<n\ln2$. A difference of two distinct binary words at $\alpha$ gives a polynomial with both extreme nonzero coefficients equal to units. Thus $\alpha$ is an algebraic unit by Gauss's lemma. If it had finite order, that order would be at least $n$ by reduction. But the [uniform finite bound on the atoms of high-order roots of unity](../../research/lehmer-mahler-measure/near-full-binary-entropy-for-prefixes-of-high-order-roots-of-unity.md) gives $A_n(\alpha)\gg n$ by retaining the first $\lfloor\epsilon n\rfloor$ sites for a sufficiently small absolute $\epsilon>0$. In the finite bound there, the order divided by the retained width is at least $1/\epsilon$, so the entropy rate on these sites is bounded below by a positive constant. Adding independent sites cannot decrease the negative log largest atom. This contradicts (1) and (2) at small $b$. Hence $\alpha$ is nontorsion.

## All masked strides from one unit

Let $\gamma$ be any algebraic unit. Every rank-$`r`$ integer sublattice $M\subseteq\Lambda_I(\gamma)$ satisfies

~~~math
                         \ln\det M\ge r H(\gamma).                       \tag{9}
~~~

Take an integer basis in echelon form with strictly increasing highest nonzero positions, obtained by integer basis operations. Gram–Schmidt subtraction leaves each leading coefficient a nonzero integer. Each resulting real polynomial is still divisible by the minimal polynomial of $\gamma$, since all original rows are. Its coefficient two-norm is at least its Mahler measure by Parseval and Jensen. This measure is at least $e^{H(\gamma)}$, by multiplicativity and the leading coefficient of the quotient. Multiplying the Gram–Schmidt lengths proves (9).

Thus $B_I(\gamma,t)\ge |I|\min(t,H(\gamma))$. At the original width, (2) gives $H(\alpha)\le b$ since $b<u$. Also $A_n(\alpha)\le2nb$, so the [degree estimate following (8)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#consequences-for-ordinary-powers) proves (4).

For (5), identifying the coordinates indexed by $I$ with those indexed by $qI$ gives

~~~math
         48 A_I(x^q)\ge B_I(x^q,u)=B_I(\alpha^q,u)
                                  \ge|I|\min\{u,H(\alpha^q)\}.
~~~

If $\gcd(q,d)=1$, the relative degree $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]$ is coprime to $q$ since $e$ divides $d$. Take $a,c$ with $ae+cq=1$. In $K=\mathbb Q(\alpha^q)$ the unit

~~~math
                  \beta=(N_{\mathbb Q(\alpha)/K}\alpha)^a(\alpha^q)^c
~~~

has $\beta^q=\alpha^q$ and generates $K$. Consequently $H(\alpha^q)=q H(\beta)\ge qh_n$ by multiplication over the embeddings of $K$. This proves (5).

## Extending the threshold at small degree

Suppose $d\ln n\le n/64$. Set $t'=n/(64d)\ge\ln n$. Since $b\ge u/n$, one has $W\le n^2$. If an integer polynomial $F$ of degree less than $W$ has coefficient one-norm at most $W^{3/2}e^{t'}$, a nonzero value at $\alpha$ satisfies

~~~math
       \ln|N_{\mathbb Q(\alpha)/\mathbb Q}F(\alpha)|
           \le d(t'+\tfrac32\ln W)+WH(\alpha)
           \le n/64+3n/64+n/256<\ln p .
~~~

The norm is an integer divisible by $p$ if $F(x)=0$, as seen by reducing multiplication by $F$ modulo the minimal polynomial. This proves (3) at the new threshold, and covers every binary difference at width $W$.

For (2), an arbitrary minimizing lattice at $t\le t'$ is spanned over the reals by integer vectors of norm at most $W e^{t'}$. Indeed each rank-$`j`$ orthogonal quotient has determinant at most $e^{jt'}$. In it there is a nonzero vector of norm at most $\sqrt j e^{t'}$ by Minkowski's convex body theorem on a cube in orthonormal coordinates. Choose a shortest vector, lift it and continue in the next orthogonal quotient. The chosen primitive lines ensure that all intermediate quotients come from primitive sublattices of the original lattice. Each Gram–Schmidt length is at most $\sqrt W e^{t'}$. Reducing each lift along previous basis vectors in reverse order makes every earlier Gram–Schmidt coefficient at most $1/2$ in absolute value, so each lifted vector has norm at most $W e^{t'}$. Its one-norm is at most $W^{3/2} e^{t'}$. Hence these vectors vanish at $\alpha$, and their rational span consists of multiples of the minimal polynomial. This proves (2) with the enlarged threshold.

Equation (5) supplies a positive rate on any of the covered masks when the indicated minimum is bounded below. At $q=1$ it still depends on the log measure of the lifted unit.

## The first change of slope at the original multiplier

The first departure from the line $mt$ alone determines growth up to absolute factors. For each $m\ge1$ define

~~~math
      \lambda_m=\min_{0\ne M\subseteq\Lambda_m(x)}
                       \frac{\ln\det M}{\mathop{\mathrm{rank}}M},\qquad
      b_m= B_m(x,u)/m.
~~~

Here $\lambda_m>0$. An integer lattice of determinant one has just one nonzero maximal minor in an integer basis matrix by Cauchy–Binet. That minor is a unit, so the lattice contains a coordinate vector, impossible in this kernel. The first change of slope of $B_m$ occurs at $\lambda_m$ by comparison with the zero lattice. At all $m$ one has

~~~math
          \min(u,\lambda_m)\le b_m,\qquad
          b_m\le 2\lambda_m
          \left(1+\frac{2u}{\ln(1/(1-e^{-2\lambda_m}))}\right).          \tag{10}
~~~

For the upper bound choose an attaining lattice $M$ of rank $r>0$ and write $I$ for the set of positions used by at least one of its elements. Put $k=|I|-r$. For each $i\in I$, the orthogonal projection of the $`i`$th coordinate vector onto the span of $M$ has norm at least $e^{-\lambda_m}$. Indeed the coordinate map is a nonzero integer functional on $M$. Its kernel has determinant at least $e^{(r-1)\lambda_m}$ by minimality. The orthogonal quotient has length at most $e^{\lambda_m}$ and takes a nonzero integer value under that functional. This gives the projection bound.

In $\mathbb R^I$ the complementary projections therefore have norms at most $\sqrt{1-e^{-2\lambda_m}}$. They generate a lattice of rank $k$ and determinant at least $1/\det M$ by completing a basis of the saturation. Choosing any $k$ independent ones and using Hadamard gives

~~~math
       k\ln(1/(1-e^{-2\lambda_m}))\le 2r\lambda_m,qquad
                    B_I(x,u)\le ku+r\lambda_m.
~~~

To pass to the whole word, the function $I\mapsto B_I(x,u)$ is increasing and submodular. The proof of monotonicity above works for deletion of any position. For submodularity place minimizers for two masks in the coordinates of their union. Their intersection and sum are admissible for the intersection and union masks. The ranks add, and the product of the covolumes of their intersection and sum is at most that of the original two lattices by projection off the common span. This proves submodularity.

Translate $I$ by each integer from $1-m$ to $m-1$, and intersect with $[0,m)$. Each resulting objective is at most $B_I(x,u)$ by monotonicity and invariance under a common shift. Each position occurs exactly $|I|$ times. Summing the successive increments in increasing order of positions, submodularity makes each increment on a smaller mask at least the corresponding increment on the whole interval. Consequently

~~~math
                       |I|B_m(x,u)\le(2m-1) B_I(x,u).
~~~

This proves (10). At $m=n$ and $b$ small, (2) also identifies the first change of slope with the corresponding native one, so (9) improves the measure conclusion to $H(\alpha)\le\lambda_n\le b$.

There is an exact estimate of the accumulated difference in the first inequality of (10). Put $B_0(x,t)=0$. Then

~~~math
 \begin{aligned}
      \max_{0\le t\le u}\big(B_m(x,t)-B_{m-1}(x,t)\big)
          &=\min(u,\lambda_m),
       \\ \sum_{m=2}^{N}\frac{b_m-\min(u,\lambda_m)}{m-1}
          &\le b_1-b_N\le u .
 \end{aligned}                                                         \tag{11}
~~~

Indeed the difference in the first line equals $t$ for $0\le t\le\lambda_m$ since $\lambda_{m-1}\ge\lambda_m$ when $m>1$. From $\lambda_m$ onwards the right derivative of the difference is nonpositive. If the shorter span is zero this follows because the longer one is nonzero, and otherwise it is the codimension inequality from the two shift embeddings. The case $m=1$ follows from $B_1(x,t)=\min(t,\ln p)$. Evaluate the difference at $u$ and use
$B_m(x,u)-B_{m-1}(x,u)=b_m-(m-1)(b_{m-1}-b_m)$.
Summation gives (11). This is an additive bound at one fixed multiplier, uniform in the prime and the ending width.
