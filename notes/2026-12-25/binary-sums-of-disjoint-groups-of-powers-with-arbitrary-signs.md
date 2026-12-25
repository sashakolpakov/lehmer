# Binary sums of disjoint groups of powers with arbitrary signs

## A lower bound for grouped bits

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil\ge3$ and $x$ a multiplier of order at least $n$ in $\mathbb F_p^\times$. Write

~~~math
    D=\{0,\ldots,n-1\},\qquad f(b)=\sum_{j\in D} b_j x^j,\qquad
    S=\ln|f(\{0,1\}^D)|,\qquad s=S/n,\qquad
    \psi_n=\left(\frac{\ln\ln n}{\ln n}\right)^3 .
~~~

Fix an integer $k\ge1$. Take any $m$ disjoint nonempty groups $I_i\subseteq D$ of size at most $k$ and arbitrary signs. Form the columns

~~~math
                  c_i=\sum_{j\in I_i}\epsilon_j x^j,\qquad
                  \epsilon_j\in\{-1,1\}.
~~~

Assume each $c_i\ne0$. Let $B$ be uniform on any nonempty affine subspace of $\mathbb F_2^m$ of codimension $h$. Use bit representatives in the ordinary sum.

**Theorem.** For $s$ sufficiently small depending only on $k$, simultaneously for all the above choices,

~~~math
        \boxed{\displaystyle
       -\ln\max_y\Pr\left(\sum_{i=1}^m B_i c_i=y\right)
                     \gg_k (m-2h)_+\,\psi_n^k .}                      \tag{1}
~~~

In particular, for $m\ge\delta n$ and $h=0$, either the original log count is at least a positive multiple of $n$ depending only on $k$, or these $m$ bits give at least $\exp(c_{k,\delta}n\psi_n^k)$ different sums. Each negative sign can be implemented by complementing a bit and translating the output.

For pairs at an algebraic unit there are [stronger powers of the measure](../2026-12-24/aligning-two-copies-of-an-arbitrary-signed-matching.md#a-power-gain-without-a-hypothesis-on-the-distances). The argument here handles any bounded group size. It also yields an [affine subspace bound](#affine-subspaces-with-repeated-linear-parts) when several positions can use the same linear part.

## Columns over one number field

Let $\alpha$ be a nontorsion algebraic unit with $0<H=\ln M(\alpha)\le 1$, where $M$ denotes Mahler measure. Fix nonzero Laurent polynomials $C_1,\ldots,C_k$ over $\mathbb Z$ with $C_j(\alpha)\ne0$. Consider $m\ge1$ nonzero columns

~~~math
            v_i=\sum_{j=1}^k \alpha^{t_{ij}} C_j(\alpha),
                   \qquad t_{ij}\in\mathbb Z .
~~~

For each $j$, assume that the $m$ integers $t_{ij}$ are distinct as $i$ varies. The lists for different $j$ can overlap. For independent fair bits $b_i$ we prove

~~~math
         \boxed{\displaystyle
             -\ln\max_y\Pr\left(\sum_i b_i v_i=y\right)
                                      \gg_k m H^k .}                  \tag{2}
~~~

There is no dependence on the degrees or heights of the $C_j$. Allowing these coefficients makes it possible to combine two terms when the difference of their exponents repeats.

### The compressed shift

Use the [projection for the contracting conjugates](../2026-12-24/the-exceptional-distances-of-a-signed-matching.md#the-cost-of-observing-one-direction). In the complex Hardy space of square summable coefficient sequences, let $\mathcal E$ be the span of the evaluation vectors at conjugates of $\alpha$ strictly inside the unit disk. Write $\Pi$ for the orthogonal projection onto $\mathcal E$ and $T$ for the compression of multiplication by the variable. Define

~~~math
        u=\frac{\Pi 1}{\sqrt{1-e^{-2H}}},\qquad A=e^{2H}-1 .
~~~

The adjoint of $T$ has the evaluation vectors as an eigenbasis, with eigenvalues the complex conjugates of these roots. Thus $T$ is invertible, $`\|T\|\le1`$, and $|\det T|=e^{-H}$ since the product of the absolute values of all conjugates is one. Also $C_j(T)$ is invertible by irreducibility. We will use

~~~math
 \begin{aligned}
      \|u\|&=1,\qquad I-T^*T=A T^*u u^* T,
      \\ \sum_{g\ge1}|u^*T^g w|^2&\le A^{-1}\|w\|^2
                                       \qquad(w\in\mathcal E).
 \end{aligned} \tag{3}
~~~

Indeed the orthogonal complement consists of multiples of the finite Blaschke product $B$ at the contracting roots, with $B(0)=e^{-H}$. The projection of $1$ is $1-e^{-H}B$. For $w\in\mathcal E$, multiplication by the variable gives $Tw+cB$ since the result is orthogonal to all multiples of the variable times $B$. Evaluating at zero gives $(Tw)(0)=-ce^{-H}$. Consequently the loss of squared norm under $T$ is $`|c|^2=A|u^*Tw|^2`$. Polarization and telescoping give (3).

### Choosing the offsets by minimizing one determinant

For $b\in\mathbb Z^k$ set

~~~math
        W_j=T^{-b_j} C_j(T),\qquad
        Ww=(W_1w,\ldots,W_kw),\qquad
        a_i=\min_j(t_{ij}+b_j).
~~~

Choose $b$ minimizing

~~~math
        \ln\det(W^* W)-\frac{2H}{m}\sum_{i=1}^m a_i .                \tag{4}
~~~

Adding the same integer to all offsets leaves the expression unchanged, since the new $W$ is the old one composed with the same inverse power of $T$ on the right. Normalize $\min_j b_j=0$. Then every $a_i$ is bounded above by $\max_j t_{ij}$. For an index attaining the largest offset, $`W^*W\succeq W_j^*W_j`$ gives the lower bound

~~~math
            \ln\det(W^*W)\ge 2H\max_j b_j+
                                \min_l 2\ln|\det C_l(T)|.
~~~

This tends to infinity with the largest offset, proving attainment.

Write $\mathcal G=W\mathcal E$ and let $\Pi_{\mathcal G}$ be the orthogonal projection onto it. The diagonal action of $T$ on the $k$ summands leaves $\mathcal G$ invariant, and its restriction $U$ there is similar to $T$ by the intertwining map $W$. Write $u_j$ for $u$ in summand $j$ and zero elsewhere. Put

~~~math
        \mu_j=\|U^*\Pi_{\mathcal G}u_j\|^2.
~~~

By (3) on the $k$ summands and the determinant of $U$,

~~~math
      A\sum_j\mu_j=\mathop{\mathrm{tr}}(I-U^*U)
                      \ge1-|\det U|^2=1-e^{-2H}.                    \tag{5}
~~~

For the inequality the squared singular values are at most one, so the sum of their deficits is at least the deficit of their product.

Decrease just $b_j$ by one. This multiplies $W_j$ on the left by $T$. The Gram matrix changes by subtracting $`A W_j^*T^*u u^*T W_j`$. Its determinant is multiplied by $1-A\mu_j$ by the rank one determinant formula. Indeed $`W(W^*W)^{-1}W^*=\Pi_{\mathcal G}`$ and the functional $`u^*TW_j`$ on the input is $`u_j^*UW`$. The multiplier is positive since the new stacked map is still injective. Each minimum $a_i$ decreases by one exactly when $j$ attained it, ties included. Therefore minimality in (4) gives

~~~math
    \frac1m\#\{i:t_{ij}+b_j=a_i\}
            \ge\frac{-\ln(1-A\mu_j)}{2H}
            \ge\frac{A\mu_j}{2H}.                                   \tag{6}
~~~

Choose $j$ with $\mu_j\ge e^{-2H}/k$ by (5). There is a set $I$ of $\gg_k m$ rows on which $j$ attains the minimum. Moreover $`\|\Pi_{\mathcal G}u_j\|\ge\sqrt{\mu_j}`$ since $U$ is a contraction. Taking $Ww$ to be the normalized projection gives vectors $y_l=W_l w$ with

~~~math
        \sum_l\|y_l\|^2=1,\qquad |u^*y_j|\ge e^{-1}/\sqrt{k}.          \tag{7}
~~~


### A common projection and the reduction in the number of terms

For $i\in I$ the starts $a_i=t_{ij}+b_j$ are distinct. Put

~~~math
    g_{il}=t_{il}+b_l-a_i\ge0,\qquad
    z_i=\sum_{l=1}^k T^{g_{il}}y_l,\qquad p_i=|u^*z_i|.
~~~

We have $`\|z_i\|\le\sqrt k`$ by (7). Write $R$ for the left hand side of (2). The [common projection test](../2026-12-24/signed-pairs-with-distances-in-a-progression.md#a-common-projection-test) in this setting gives

~~~math
                 R\gg \frac{H}{k|I|}\left(\sum_{i\in I}p_i\right)^2 .     \tag{8}
~~~

Here are the details. Restricting to $I$ can only raise the largest atom, since adding the remaining terms acts by convolution. Represent the columns in the integral power basis of $\mathbb Z[\alpha]$, possible also for negative exponents since $\alpha$ is a unit. Order $I$ by decreasing $a_i$. Let $\lambda_i$ be the minimum squared Euclidean norm of real coefficients expressing the vector for $v_i$ as a combination of its predecessors. Set $\lambda_i=\infty$ if the rank increases. The [truncated Gaussian estimate (2)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list) yields

~~~math
   R\ge\sum_{i\in I}\ln\frac{J(c/\lambda_i)}{J(c/\lambda_i+c)}
       \gg\sum_{i\in I}\frac{\lambda_i}{1+\lambda_i},\qquad
   c=\pi^2/2,\qquad J(v)=\int_{-1/2}^{1/2}\exp(-vt^2)\,dt .
~~~

Indeed the least squared norm is the quadratic form of the pseudoinverse of the preceding sum of outer products, by singular value decomposition. The logarithm is positive and continuous up to $\lambda_i=\infty$, where the last fraction is interpreted as one. As $\lambda_i\to0$ the logarithm is asymptotic to $\lambda_i/2$ by the exponentially small tails outside the integration interval.

For a finite $\lambda_i$, the minimizing relation holds at every conjugate by evaluation of the real coordinate identity. Thus it holds with $T$ substituted for $\alpha$ since $T$ is diagonalizable with spectrum among these conjugates. Multiply by $T^{-a_i}$, apply to $w$ from (7), and apply $`u^*`$. The left side is $`u^*z_i`$. By Cauchy–Schwarz,

~~~math
    p_i^2\le\lambda_i L_i,\qquad
    L_i=\sum_{\substack{h\in I\\a_h>a_i}} |u^*T^{a_h-a_i}z_h|^2 .
~~~

For each fixed $h$ the positive differences $a_h-a_i$ are distinct as $i$ varies. Hence (3) gives

~~~math
     \sum_{i\in I}L_i\le A^{-1}\sum_{h\in I}\|z_h\|^2
                                    \le k|I|/A .
~~~

Now $\lambda_i/(1+\lambda_i)\ge p_i^2/(L_i+p_i^2)$ even at a rank increase, with $0/0$ interpreted as zero. Summing and applying Cauchy–Schwarz gives (8) since $\sum_i (L_i+p_i^2)\le k|I|(1+1/A)\ll k|I|/H$.

If at least half of $I$ has $p_i\ge1/(2e\sqrt{k})$, (8) proves $R\gg_k mH$. This always covers $k=1$. Otherwise, on at least half of $I$ there is some $l\ne j$ with

~~~math
                 |u^*T^{g_{il}}y_l|\ge\frac1{2e k^{3/2}},
~~~

by (7), since $g_{ij}=0$. By (3) and (7), summing the squared observations over all $l$ and all $g\ge0$ costs at most $1+1/A$. Thus only $O_k(1/H)$ pairs $(l,g)$ can meet the threshold. A fixed pair occurs on $\gg_k mH$ rows. Keep these rows. On this sublist the two terms in positions $j,l$ combine to

~~~math
              \alpha^{t_{ij}}\left(C_j(\alpha)
                       +\alpha^{g+b_j-b_l}C_l(\alpha)\right).
~~~

If the bracket vanishes, delete both terms. Otherwise use the bracket as one coefficient with exponents $t_{ij}$. At least one term remains since every column is nonzero. The new list satisfies the same distinctness condition with at most $k-1$ terms. By induction on $k$ its negative log largest atom is $\gg_k mH\cdot H^{k-1}$ since $H\le1$. This proves (2).

## Returning to the original prime

For a list of $N$ elements of an abelian group, let $\Lambda\subseteq\mathbb Z^N$ be its lattice of integer relations. Write

~~~math
    B_q(\Lambda)=\min_{M\subseteq\Lambda}
       \big(\ln\det M+q(N-\mathop{\mathrm{rank}} M)\big),
                    \qquad q_0=\ln\sqrt2,
~~~

where the minimum runs over sublattices, with determinant the covolume in the span and $\det 0=1$. Choose a minimizer $M_q(\Lambda)$ of greatest rank. With independent fair bits, negative log largest atom $R$ and log support $S'$ of the list, the [binary determinant comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group) gives

~~~math
                     R\le S'\le2B_{q_0}(\Lambda)\le96R .
~~~

Apply the [common lift](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection) to the full list of $n$ powers at $x$, with kernel $\Lambda_x$. For $s$ sufficiently small depending only on $k$, there is a parameter $t\gg\ln(1/s)/s$ with $t\ge q_0+\frac12\ln k$. The lift gives a nontorsion algebraic unit $\alpha$ of degree at most $n$, reducing to $x$, with $H\le1$. Every vector in $M_t(\Lambda_x)$ vanishes at $\alpha$ as a coefficient list, since the minimal polynomial is a factor of their common gcd.

For any sublist of $m'$ grouped columns, write $\Lambda'$ for its kernel at $x$ and $\Lambda''$ for its kernel at $\alpha$. The map $F:\mathbb Z^{m'}\to\mathbb Z^n$ with the signed group indicators as columns has operator norm at most $\sqrt k$ by disjointness. It sends $\Lambda'$ into $\Lambda_x$. In fact

~~~math
                F M_{q_0}(\Lambda')\subseteq M_t(\Lambda_x).
~~~

To see this, put $M=M_{q_0}(\Lambda')$, $L=M_t(\Lambda_x)$ and let $\pi$ be projection off the real span of $L$. The lattice $L$ is saturated inside $\Lambda_x$ since enlarging it within its span would reduce its determinant. Any sublattice of $\pi\Lambda_x$ of positive rank $r$ has determinant strictly greater than $e^{tr}$ by adjoining lifts of a basis to $L$ and using optimality and the greatest rank choice. On the other hand, any orthogonal quotient of $M$ by a primitive sublattice has determinant at most $e^{q_0 r}$ for quotient rank $r$, by comparison with that sublattice in the minimum. Take the quotient by the kernel of $\pi F$ on $M$. Its image has determinant at most $k^{r/2}e^{q_0r}$ by the operator norm. This forces $r=0$, proving the containment.

Thus $M_{q_0}(\Lambda')\subseteq\Lambda''\subseteq\Lambda'$, where the last inclusion follows by reduction. The two grouped lattices have equal $B_{q_0}$. At $\alpha$ the columns are nonzero since their reductions are nonzero. Order the terms of each group by exponent and take the most frequent length and sign pattern, retaining at least $m'/2^{k+1}$ columns if $m'>0$. Disjointness gives the distinctness in (2), with coefficients equal to signs. Therefore $R\gg_k m'H^k$ at $\alpha$, and by the determinant comparison the same bound holds at $x$ with a possible absolute factor loss. We have $H\gg\psi_n$ by the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#a-radial-saving-in-the-powered-discriminant-bound), eventual monotonicity of the rate and finiteness of the units of bounded degree with $H\le1$. This proves a bound $R\ge c_k m'\psi_n^k$ for independent bits on every sublist.

### Imposing binary equations

Use the [two choices of pivot columns](the-number-of-distinct-ordinary-sums-in-every-binary-affine-subspace.md#a-finite-inequality-from-two-choices-of-pivot-columns) for a check matrix of rank $h$ defining the affine subspace in (1). Choose a basis $P$ of its columns, then a basis $Q$ of the columns left after removing $P$. Write $W$ for the remaining indices, so $|W|\ge m-2h$.

Take $B'$ an independent copy conditional on the values of $B$ on $P$. The difference $\Delta=B+B'$ over $\mathbb F_2$ is uniform on the homogeneous kernel with zeros on $P$, independently of $B$. Its bits on $W$ are independent fair bits by the pivot choice $Q$. The bits of $B$ outside $P$ are independent and fair by the choice of $P$. For each fixed $\Delta$ the difference of the two ordinary readings is

~~~math
               \sum_{i:\Delta_i=1}(2B_i-1)c_i .
~~~

The selected indices in $Q$ contribute independent noise. Since $p$ is odd, the sublist bound on the selected indices in $W$ gives a conditional collision probability at most $`\exp(-c_k\psi_n^k|\{i\in W:\Delta_i=1\}|)`$. The square of any atom is bounded by the collision probability by Jensen's inequality applied to the conditional atom given the bits on $P$. Averaging over $\Delta$ bounds this square by

~~~math
               \left(\frac{1+\exp(-c_k\psi_n^k)}2\right)^{|W|}.
~~~

This proves (1) since $0<\psi_n\le1$.

## Affine subspaces with repeated linear parts

Let $V$ be any nonempty affine subspace of the original binary cube. Parametrize it by $z\in\mathbb F_2^d$ with $b_j(z)=a_j+\ell_j(z)$ in $\mathbb F_2$, where $\ell_j$ is linear. For each distinct nonzero linear form $\ell$ in this list put

~~~math
       c_\ell=\sum_{j:\ell_j=\ell}(-1)^{a_j}x^j .
~~~

Discard forms with $c_\ell=0$. Writing $`[\,\cdot\,]`$ for the bit representative, the ordinary reading is

~~~math
           f(b(z))=\text{constant}+\sum_\ell c_\ell[\ell(z)] .
~~~

Let $r$ be the rank over $\mathbb F_2$ of the remaining forms occurring at most $k$ times each. For $s$ sufficiently small depending only on $k$ we have

~~~math
    \boxed{\displaystyle S_V=\ln|f(V)|\gg_k
                         \left(\frac rn\right)^3 n\psi_n^k .}             \tag{9}
~~~

In particular, if the rank of all remaining forms is at least $\delta n$ with $0<\delta\le1$, take $k=\lceil2/\delta\rceil$. At most $n/(k+1)$ distinct forms occur more than $k$ times, so $r\ge\delta n/2$. This gives $S_V\gg_\delta n\psi_n^k$ in the small $s$ regime. The rank condition concerns the forms after cancellation. A nonzero form whose entire signed group sums to zero cannot affect the reading.

To prove (9), observe that the Walsh characters $(-1)^{\ell(z)}=1-2[\ell(z)]$ are orthogonal under summation over $z$ in $\mathbb F_p$, with squared sum $2^d\ne0$. Hence if $r>0$ the reading is nonconstant. This proves (9) when $r\sqrt{r/n}<16$ since $r^3/n<256$. The case $r=0$ is immediate.

Otherwise choose $r$ independent forms of multiplicity at most $k$ among those remaining. Select a uniform subset of

~~~math
           q=\left\lfloor\frac r8\sqrt{r/n}\right\rfloor
                         \ge\frac r{16}\sqrt{r/n}
~~~

of these forms and let $L$ be its span. Take $w_0\in\mathbb F_2^d$ on which each selected form is one, possible by independence. Take $t$ independent uniform shifts $w_1,\ldots,w_t$ in the annihilator $L^\perp$, where $16n/q\le2^t<32n/q$. Consider in $\mathbb F_p$ the function

~~~math
         2^{-(t+1)}\sum_{\epsilon\in\mathbb F_2^{t+1}}
               (-1)^{\epsilon_0}
                  f\left(b\left(z+\sum_{j=0}^t\epsilon_j w_j\right)\right).
~~~

On the Walsh expansion this keeps exactly the terms with $\ell(w_0)=1$ and $\ell(w_j)=0$ for $1\le j\le t$. Thus up to a constant this is the ordinary sum on the kept forms with the same coefficients. The log size of its image is at most $2^{t+1}S_V$.

The $q$ selected forms are all kept. Any additional kept form inside $L$ must have an expansion in the original $r$ independent forms of odd weight at least three, supported on the selected subset. For each such expansion the probability of inclusion is at most $(q/r)^3$ by sampling without replacement. Conditional on the subset, a form outside $L$ has probability at most $2^{-t}$ to be kept since it is nontrivial on the annihilator. There are at most $n$ forms altogether, so the expected number of extra forms is at most

~~~math
                n\left((q/r)^3+2^{-t}\right)\le q/8 .
~~~

Fix a choice with $e\le q/8$ extra forms. Restrict $z$ so those $e$ forms all vanish. This is a linear condition of codimension at most $e$, and the selected $q$ bits still range over a subspace of codimension at most $e$ in $\mathbb F_2^q$ by their original independence. Their coefficients are nonzero signed sums on disjoint groups of size at most $k$. By (1) and the fact that log support is at least the negative log largest atom,

~~~math
           2^{t+1}S_V\gg_k(q-2e)\psi_n^k,\qquad
           S_V\gg_k \frac{q^2}{n}\psi_n^k
                          \gg_k\frac{r^3}{n^2}\psi_n^k .
~~~

This proves (9). The dependence on $n$ in $\psi_n$ still permits the rate per position to tend to zero.
