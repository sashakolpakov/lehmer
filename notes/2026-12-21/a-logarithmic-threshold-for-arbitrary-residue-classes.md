# A logarithmic threshold for arbitrary residue classes

## Keeping the entropy of the whole word

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, put $H=\ln M(\alpha)$, and suppose $\beta=\alpha^q$ still has degree $d$. Thus $s=\ln M(\beta)=qH$. Keep any $m\ge2$ residue classes $`A\subseteq\{0,\ldots,q-1\}`$. At width $N\ge1$ per class consider the sum

~~~math
       Y=\sum_{a\in A}\sum_{j=0}^{N-1}
                       B_{a,j}\alpha^a\beta^j
~~~

with independent fair bits. Use $\Lambda_N$ for its lattice of integer relations and put

~~~math
 C_v(N)=\min_{L\subseteq\Lambda_N}
    \{\ln\det L+v(mN-\mathop{\mathrm{rank}}L)\},
~~~

with Euclidean covolumes in the spans and $\det 0=1$.

**Theorem.** At every width, every nonzero relation sublattice satisfies

~~~math
 \boxed{\displaystyle
       \frac{\ln\det L}{\mathop{\mathrm{rank}}L}
         \ge \min\left\{\frac{s}{m},\frac{\ln m}{2(m-1)}\right\}.}     \tag{1}
~~~

This holds even with $\alpha^a$ replaced by arbitrary nonzero scalars in $\mathbb Q(\beta)$, allowing repetitions. In that generality the second term is sharp. For identical scalars the zero-sum lattice on the $m$ coefficients at a single time has determinant $\sqrt m$ and rank $m-1$. The [earlier estimate for several rows](../2026-12-09/the-slopes-of-two-binary-lane-relations-at-small-measure.md#deleted-positions-and-periodic-masks) gives the floor $s/m$ for $s\le(m/2)\ln(m/(m-1))$. The threshold here grows like $(\ln m)/2$.

There is a further gain for residue classes with sufficiently many additive relations. Use the original scalars $\alpha^a$. Call an **integer lift** on $D\subseteq A$ a choice of integers $l_a\equiv a\pmod q$ such that

~~~math
     l_a+l_b=l_c+l_d\qquad
       (a,b,c,d\in D,\quad a+b\equiv c+d\pmod q).
~~~

Repeated entries are allowed. For $0<v<1/4$ we have the following implication at every width.

~~~math
 \boxed{\begin{gathered}
    s\le\ln(1/(4v)),\qquad
    \text{no }D\subseteq A\text{ of size }>m-s/v
                        \text{ admits an integer lift}
    \\[2pt]
                       \Longrightarrow\quad C_v(N)\ge Ns .
 \end{gathered}}                                                     \tag{2}
~~~

For example, take any fixed $0<\delta<1$, $v=m^{-1+\delta/2}$ and $s\le(1-\delta)\ln m$. For large $m$ the logarithmic inequality holds, and it suffices that deleting fewer than $s/v$ classes cannot leave an integer lift. Examples below include sparse sets in prime cycles.

For the entropy conclusion let $m\to\infty$. In either of the following ranges the negative log peak, collision entropy, Shannon entropy and log support are all at least $(1-o(1))Ns$, uniformly in $N$.

* Every choice of $A$ with $s\le m\ln m/(2(m-1))$.
* The hypotheses of (2) with $v\to0$.

Indeed in the first case $C_{s/m}(N)=Ns$ by (1), with $s/m\to0$. In both cases use the [scalar Fourier estimate (3)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets) with auxiliary integer $\lfloor 1/v\rfloor$ at the indicated parameter $v$. The absolute characteristic factor for one bit is at most $\exp(-(1-\cos y)/4)$ at angle $y$. Fourier inversion thus bounds the negative log peak below by $(1-o(1))C_v(N)$.

For the original powers all these quantities are **asymptotic to $Ns$** whenever $d\ln(5qN)=o(Ns)$. The entire length-$`qN`$ word has log support at most $Ns+d\ln(5qN)$ by [embedding boxes](an-exact-abel-extremum-and-its-sharp-cutoff-for-paired-prime-strides.md#a-simultaneous-lift-at-every-prime). The lower bounds and the asymptotic also apply to any reduction at a prime $p$ with $Ns+d\ln(qN)<\ln p$. Indeed the absolute norm of a nonzero difference on the whole word is at most $(qN)^d e^{Ns}$, so distinct readings stay distinct. In particular this applies at bit length $qN$ under the preceding small-error condition, since $H=s/q\to0$ in both ranges. No assertion here gives an absolute positive lower bound on $H$.

## Shifting at fixed cost

We give the common argument for arbitrary nonzero scalars. Fix $v>0$, the source and the list of $m$ rows. Suppose at some width $N$ that $C_v(N)<Ns$ and $C_v(N)<vmN$. By using disjoint copies of a trial lattice, at all multiples $J$ of $N$ we have

~~~math
         C_v(J)\le J C_v(N)/N .
~~~

Write $M_J$ for the greatest-rank minimizer at width $J$. Padding and every fitting common shift of the rows send these minimizers into the larger ones by [isometric inclusion](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#what-deleting-one-coordinate-costs). Indeed the map preserves relations since a shift multiplies the reading by a power of $\beta$.

Represent the rows as coefficient lists of polynomials in $T$. The spans of the minimizers over $\mathbb Q(T)$ stabilize, by nesting, at a space $W\subseteq\mathbb Q(T)^m$ of dimension $r\ge1$. Along the multiples of $N$,

~~~math
            k_J=\mathop{\mathrm{rank}} M_J=rJ-O(1).                     \tag{3}
~~~

In fact the shifts of a fixed polynomial basis from an earlier minimizer supply the lower bound. Projecting onto any $r$ coordinates giving an isomorphism on $W$ gives the upper bound. All bounded errors here and below may depend on the fixed source, list, threshold and initial width.

The space $W$ contains no coordinate axis. Otherwise a projection onto the other rows has polynomial rank $r-1$ and therefore rational rank at most $(r-1)J$, by again selecting independent coordinates. The kernel in $M_J$ has rank at least $J-O(1)$ on one row. On a single row every rank-$`h`$ relation sublattice has log determinant at least $hs$. Use integer elimination in increasing order of last nonzero position. Each orthogonal residual remains divisible over the reals by the minimal polynomial of $\beta$, with nonzero integer leading coefficient unchanged. Jensen's inequality and Parseval give length at least $e^s$. The image on the other rows is integral, with covolume at least one, and projection contracts the orthogonal quotient by the kernel. This gives $\ln\det M_J\ge Js-O(1)$, contradicting the strict cost bound. In particular $r<m$.

## Volume in several coordinate projections

There are at least $r+1$ different sets of $r$ coordinates projecting $W$ isomorphically. Fix one such set. Each member can be replaced by an outside coordinate, since otherwise $W$ would contain its coordinate axis. Choose $r+1$ of these sets including the initial one and call the family $\mathcal B$.

Evaluate the polynomial lists at $J$ equally spaced points of the unit circle, choosing a common rotation so that the fixed polynomial basis retains rank $r$ in every selected projection at every point. Only finitely many rotations are forbidden. Evaluation divided by $\sqrt J$ is unitary on each row and commutes with row projection. Thus the complexified span of $M_J$ maps into the orthogonal sum of the $J$ evaluated spaces $W_z$ of dimension $r$. Membership follows from vanishing of the augmented minors as polynomial identities.

For $B\in\mathcal B$ write $b_B(z)$ for the volume ratio of the coordinate projection on $W_z$, the absolute determinant in orthonormal bases. Cauchy–Binet gives

~~~math
                      \sum_{B\in\mathcal B} b_B(z)^2\le1 .
~~~

The volume ratio of this same projection on the span of $M_J$ is at most the product of the largest $k_J$ singular values on the direct sum, by the exterior power norm. Complexification leaves the original real volume ratio unchanged. By (3) only $O(1)$ singular values are omitted. Remove all frequencies at which an omission occurs for **any** chosen projection. There remain $J-O(1)$ frequencies. Since all singular values are at most one, the volume ratio for each $B$ is bounded above by the product of $b_B(z)$ on those remaining frequencies. Taking the geometric mean over $B$, we find a projection with volume ratio at most $(r+1)^{-(J-O(1))/2}$. It maps $M_J$ injectively to an integer lattice. Hence

~~~math
             \ln\det M_J\ge \tfrac12 J\ln(r+1)-O(1).
~~~

To prove (1) take $v$ equal to its right side. A violating lattice would give both strict inequalities at the start of the shift argument. But $\ln\det M_J<v k_J$ with a saving linear in $J$, whereas $vr\le\tfrac12\ln(r+1)$ since $\ln(1+x)/x$ decreases for $x>0$. This is impossible.

## Two copies and an additive quadruple

Assume the hypotheses of (2). They imply $m>s/v$, since the empty set admits an integer lift. If $C_v(N)<Ns$, both strict inequalities for the shift argument hold. Let $D$ be the set of coordinates used by $W$, and put $b=|D|$. Since $v(mJ-k_J)\le C_v(J)$ we have $b\ge r>m-s/v$.

For a coordinate used by $M_J$ the squared length of its unit vector projected off the minimizing span is at most $1-e^{-2v}\le 2v$. Moreover if $k^+$ is the number of used coordinates minus $k_J$, the [active coordinate estimate (4)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#what-deleting-one-coordinate-costs) gives

~~~math
             k^+\ln(1/(2v))\le 2\ln\det M_J .
~~~

Here $k^+=(b-r)J+O(1)$ since all but $O(1)$ positions in every used row are active by shifting a fixed basis. Thus $b-r<2$ by $C_v(J)<Js$ and $s\le\ln(1/(4v))$. As $W$ contains no axis, $b-r=1$. On these $b$ rows write $W$ as the kernel of a row of rational functions $(u_a(T))_{a\in D}$. All $u_a$ are nonzero.

For any $a,b',c,d'\in D$ with $a+b'\equiv c+d'\pmod q$, interchange the sides if necessary to put $`e=(a+b'-c-d')/q\in\{0,1\}`$. We claim

~~~math
                     u_a u_{b'}=T^e u_c u_{d'}.                      \tag{4}
~~~

The case $a=d'$ or $b'=c$ is trivial. Otherwise take two independent coordinate copies of $M_J$ on the used rows. Identify the following pairs of positions by replacing each pair of coefficients by their sum and leaving all unpaired coefficients alone.

* Pair row $a$ of the first copy at time $j$ with row $c$ of the second at $j+e$, for $0\le j<J-e$.
* Pair row $d'$ of the first copy at time $j$ with row $b'$ of the second at $j$, for $0\le j<J$.

If (4) fails, the map is injective on the span of the two lattices. Indeed a kernel vector has polynomial rows of the form $(P e_a+Q e_{d'},-T^e P e_c-Q e_{b'})$, using row unit vectors. The two equations for membership in $W$ have nonzero determinant by failure of (4), so $P=Q=0$.

The image is a relation lattice for the scalar reading obtained by adding the first reading to $\alpha^{d'-b'}$ times the second. The weights within each pair agree, by $a=c+eq+d'-b'$. There are $2(b-1)J+e$ output coordinates, and the putatively injective image has rank $2(b-1)J-O(1)$. On the $J$ positions of the second family of pairs its weights are $\alpha^{d'}\beta^j$. Projecting away those $J$ positions therefore leaves a kernel of rank $J-O(1)$ on that single row. The scalar determinant argument above shows the log determinant of the image is at least $Js-O(1)$.

For an upper bound first project orthogonally off the span of the normalized pair differences. Let $V$ have orthonormal columns spanning the two input lattices and $U$ have the normalized differences as columns. The squared volume ratio is

~~~math
       \det(I-V^*UU^*V)=\det(I-U^*VV^*U).
~~~

The diagonal entries on the right are at most $2v$ except for $O(1)$ pairs, by the coordinate projection bound in the two orthogonal copies. All entries on the diagonal are at most one. Hadamard's inequality gives a volume ratio at most $(2v)^{J-O(1)}$. Replacing the normalized sums by ordinary sums costs at most $(\sqrt2)^{2J}$. The log determinant of the image is therefore at most

~~~math
            2 J C_v(N)/N+J\ln(4v)+O(1).
~~~

Its linear coefficient is strictly below $s$ by the assumed violation and the bound on $s$. This contradiction proves (4). Taking orders at $T=0$ gives an integer lift $`l_a=a-q\mathop{\mathrm{ord}}_0 u_a`$ on $D$, contrary to (2). This finishes the proof.

## Sets with no integer lift after deletions

If $|D|>(q+1)/2$ then no integer lift is possible. Its set of labels $E'$ would satisfy $|E'+E'|=|D+D|\le q$ by the quadruple property and reduction. But ordering the labels gives $|E'+E'|\ge2|D|-1$ by adding the smallest to every label and then the largest to all except the smallest.

There are sparse examples even for prime $q$. In the cycle put

~~~math
     E=\{-1,0\}\cup\{\lfloor q/2^j\rfloor : 1\le j\le\lfloor\log_2 q\rfloor\}.
~~~

No translate of $E$ admits an integer lift. Otherwise subtract the label at the translated zero and write $f$ for the resulting function on $E$. Then $f(-1)=-f(1)$ and $f(1)\equiv1\pmod q$. Writing $z_j=\lfloor q/2^j\rfloor$ and $z_0=0$ in the cycle, the quadruples $2z_j=z_{j-1}-\epsilon_j$ with $`\epsilon_j\in\{0,1\}`$ give

~~~math
             f(z_{j-1})=2f(z_j)+\epsilon_j f(1).
~~~

Starting at $z_{\lfloor\log_2 q\rfloor}=1$ gives $0=f(z_0)=qf(1)$, impossible.

For example take $\lfloor\sqrt q\rfloor$ disjoint translates of $E$ for large $q$. They exist greedily since each previous translate forbids at most $|E|^2$ shifts. Their union has $m\asymp\sqrt q\ln q$ residues. With $v=m^{-1+\delta/2}$ and $s\le(1-\delta)\ln m$, we have $s/v=o(\sqrt q)$, so every deletion of fewer than $s/v$ residues leaves an intact translate. This verifies the combinatorial condition in (2) without using any proper subgroup of the cycle.
