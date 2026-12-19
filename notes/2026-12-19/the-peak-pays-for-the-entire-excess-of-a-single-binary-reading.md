# The peak pays for the entire excess of a single binary reading

Let $y$ be a nontorsion algebraic unit, or a nonzero residue of order at least $n$ at an odd prime of bit length $n$. Evaluate the binary words of width $n$ at $y$ starting with exponent zero. Write $S$ for log support size, $h$ for Shannon entropy and $A$ for minus the logarithm of the largest probability. Use nats, with independent bits of arbitrary biases in $[1/4,3/4]$. Assume $s=S/n$ is sufficiently small.

In width $j$ write $\Lambda_j$ for the integer kernel of evaluation, and put

~~~math
             B_t(j)=\min_{M\subseteq\Lambda_j}
                         ((j-\mathop{\mathrm{rank}}M)t+\ln\det M).
~~~

Use Euclidean covolumes in the spans, $\det0=1$, and the greatest-rank minimizer $M_j(t)$. Let $u=\ln\sqrt2$. Take $F$ to be the primitive gcd of the rows of $M_n(u)$, normalized to have positive leading coefficient, and $H=\ln M(F)$ its log Mahler measure. The gcd is monic, has unit constant coefficient and vanishes at $y$ in the given model. Write $E_F(k)$ for log volume of the first $k$ coefficient shifts of $F$ minus $kH$.

**Theorem.** With absolute constants, simultaneously for all the biases,

~~~math
 \boxed{\displaystyle
             S\ge h\ge A\ge nH(1-Ce^{-c/H})+c(S-nH).}                 \tag{1}
~~~

Use zero for the exponentially small correction if $H=0$. Furthermore

~~~math
       S-nH\asymp B_u(n)-nH\asymp E_F(n) .
~~~

The lower bound in (1) also holds if $F$ is replaced by any of its monic divisors, since the right side is increasing in $H$ for $0\le H\le s$ with $c$ sufficiently small. This includes any later polynomial dividing all the indicated minimizing rows, as in the [joint estimate for power readings](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#choosing-the-polynomial).

Thus the entire support excess over the measure term contributes to the peak bound, even if it greatly exceeds the known explicit lower bounds in terms of the degree. This leaves open whether the support itself grows at a uniformly positive exponential rate.

The proof keeps track of the full sequence of minimizing lattices in Fourier inversion. Whenever their codimension drops, we impose the new dual congruences **before** adding the next bit. The cost of summing their integer targets is bounded by an absolute constant per dropped dimension. A varying number of colors in Hölder's inequality then lets the error be charged to the successive lattice increments above $H$.

## Setup for the Fourier estimate

Fix a sufficiently small absolute $\lambda\in(0,u)$. For now write $M_j=M_j(\lambda)$, $`k_j=j-\mathop{\mathrm{rank}}M_j`$, $B(j)=B_\lambda(j)$. The [variational inequalities and nesting](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) give the following properties.

* Padding on either side takes $M_i$ into $M_j$ for $i\le j$. Its padded rows are also in $M_n(u)$ if $j\le n$.
* Every rank-$`r`$ orthogonal quotient of $M_j$ has determinant at most $e^{\lambda r}$. Every sublattice of the projection of $\Lambda_j$ off $M_j$ has determinant at least one.
* For $j\le n$ each $M_j$ is saturated in $\mathbb Z^j$. Indeed for a prime the saturation index divides that prime and is at most $e^{\lambda n}<p$. The native kernel is saturated.

Let $\ell$ be the first width with $M_\ell\ne0$. We have $2\le\ell\le n/3$ for small $s$, since $B(n)\le B_u(n)\le48S$ by [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md), and $B$ is increasing. By the [early polynomial argument](one-early-relation-and-the-entire-determinant-increase-at-all-later-widths.md#how-early-a-polynomial-suffices) there is an $m$ with $2\ell\le m\le(2+4\lambda)\ell$ such that $M_m$ consists of all fitting multiples of a monic polynomial $Q$ of degree $d=k_m\le4\lambda\ell$ with unit constant term. The proof uses just the preceding properties and shift invariance, so applies to either kernel. In particular, for every $j\ge m$ through $n$, all fitting shifts of $Q$ belong to $M_j$.

Put $\delta_j=B(j)-B(j-1)$ for $m<j\le n$. These increments decrease weakly by [submodularity on masks](the-probability-of-completing-a-binary-tail-to-a-prescribed-residue.md#the-contribution-of-the-earlier-bits) and shift invariance. They are at most $\lambda$ by padding. Put

~~~math
        K_j=M_j\cap\mathbb Z^{j-1},\qquad
        r_j=\mathop{\mathrm{rank}}K_j-\mathop{\mathrm{rank}}M_{j-1}
                                      =k_{j-1}-k_j .
~~~

Here we identify the first $j-1$ coordinates with vectors having last coordinate zero. The translate of $Q$ ending at site $j$ has last coefficient one, so together with $K_j$ it generates $M_j$. Write $\mu_j$ for its distance from the span of $K_j$. Then

~~~math
       0<\ln\mu_j\le\delta_j,\qquad \ln\mu_j\ge H,\qquad
             \sum_{j=m+1}^n r_j=d-k_n .                              \tag{2}
~~~

Indeed the shorter cost of the trial $K_j$ is $B(j)-\ln\mu_j$. The residual polynomial is a monic real multiple of $F$ in the sense that it is divisible by $F$ over the reals and its leading coefficient is one. Jensen and the coefficient norm bound give $\mu_j\ge e^H$. Strict $\mu_j>1$ holds since equality would put the last coordinate vector into the saturated $M_j$, impossible for nonzero $y$.

Finally every positive rank-$`r`$ orthogonal quotient of $K_j$ has determinant at most $e^{2\lambda r}$. Quotient $M_j$ by the same primitive sublattice of $K_j$. Its determinant is the indicated quotient determinant times $\mu_j$, and is at most $e^{\lambda(r+1)}$.

## The shrinking spaces for the frequencies

Let $T_j$ denote the lattice of all fitting multiples of $Q$ in width $j\ge m$. Take a $d$ by $n$ real matrix $P$ with orthonormal rows spanning the orthogonal complement of $T_n$. Write $v_i$ for its columns, $P_j$ for the first $j$ columns, and

~~~math
   G_j=P_jP_j^*,\qquad \Gamma_j=P_j M_j,\qquad
                      W_j=(\mathop{\mathrm{span}}\Gamma_j)^\perp .
~~~

Here $`*`$ denotes transpose. The kernel of $P_j$ is the span of $T_j$, so $G_j$ is positive definite. The $\Gamma_j$ are nested lattices of ranks $d-k_j$ with $\Gamma_m=0$. They are rational projections in orthonormal coordinates. More explicitly $P\mathbb Z^n$ is a lattice by rationality of the projected space before taking coordinates. At each step $\Gamma_j=P_{j-1}K_j$, because the added shift of $Q$ maps to zero.

The inclusion $\Gamma_{j-1}\subseteq\Gamma_j$ is primitive since $M_{j-1}$ is saturated in $K_j$ and both contain the kernel $T_{j-1}$ of the integer map $P_{j-1}$. We will impose the new constraints on the frequencies in $W_{j-1}$ using the projected lattice

~~~math
     L_j=\mathop{\mathrm{proj}}_{W_{j-1}}P_{j-1}K_j,\qquad
                  C_j=G_{j-1}|_{W_{j-1}} .
~~~

Restrictions of matrices here denote restrictions of quadratic forms. Two facts are needed.

First the dual of $C_j^{-1/2}L_j$ in its span has every rank-$`r`$ sublattice of determinant at least $e^{-2\lambda r}$. Indeed

~~~math
           C_j^{-1/2}\mathop{\mathrm{proj}}_{W_{j-1}}P_{j-1}
~~~

has orthonormal rows and kernel the span of $M_{j-1}$ by dimension and vanishing. Hence $C_j^{-1/2}L_j$ is isometric to the orthogonal quotient of $K_j$ by $M_{j-1}$. All its orthogonal quotients enjoy the bound just proved for $K_j$, giving the claim by duality. In detail a primitive sublattice of the dual is dual to projection of the original lattice onto its span, and passing to a finite-index sublattice only increases determinant.

Second the leverage of $v_j$ on $W_j$ is small. For $\xi\in W_j$,

~~~math
             |\xi^*v_j|^2\le(\mu_j^2-1)\xi^*G_{j-1}\xi
                              \le 3\delta_j\,\xi^*G_{j-1}\xi .         \tag{3}
~~~

The residual giving $\mu_j$ is $(b,1)$ with $`\|b\|^2=\mu_j^2-1`$. Its image has zero inner product with $\xi$, so apply Cauchy–Schwarz. Importantly (3) uses the space **after** imposing the new constraints.

## A varying number of colors

Choose a sufficiently small absolute $\beta>0$, then take $\lambda$ sufficiently small in terms of it. For each $j>m$ take $t_j$ the largest power of two at most

~~~math
              \frac{\beta}{H+\sqrt{\delta_j-H}} .
~~~

These are well-defined by (2), at least one, and nondecreasing. There are $t=t_n$ lists of indices, called colors, with index $j$ appearing in $t/t_j$ colors. We can choose the lists so that, writing

~~~math
        G_{i,b}=G_m+\sum_{m\lt j\le i,\ j\in b}t_j v_jv_j^* ,
~~~

for every color $b$ we have

~~~math
          \tfrac12 G_i\preceq G_{i,b}\preceq 2G_i
                    \quad\text{on }W_i,\qquad m\le i\le n .           \tag{4}
~~~

### One split on decreasing subspaces

Use the [signing and least-squares argument](a-finite-gram-lower-bound-for-entropy-gained-at-every-stride.md#a-partition-for-all-prefixes) with the following modification. Start with a positive definite covariance represented by an initial block of columns and follow it by a list of columns $a_i$ to split. At every position $i$ in this latter list take a subspace $U_i$, decreasing with the position. Suppose that on $U_i$, $`a_i a_i^*`$ is bounded by $\epsilon$ times the covariance through position $i$. Then we can sign just the latter list so that every signed prefix sum of the $`a_i a_i^*`$ has magnitude in quadratic form order at most $C\epsilon^{1/4}$ times the unsigned covariance **including** the initial block, on the subspace at the cut.

For detail, represent the initial block by sufficiently many tiny pieces of an eigenbasis, so each outer product is at most $\epsilon$ times its block covariance. Fit the initial block of scalar observations jointly by a linear functional on the ambient space. At every subsequent step fit all observations so far by a functional with coefficient vector in $U_i$ and predict the current entry. This defines a linear operator $L$ whose rows have squared norm at most $\epsilon$ by the assumed leverage bound on the corresponding space. The residual operator $I-L$ remains a contraction. Each newly recorded squared residual is bounded by the increase in the minimum sum of squares because the latest fit is still admissible in the preceding space. Thus $`\|L\|\le2`$.

Apply the cited row signing to $L$, so the signed sum of squares of its predictions is bounded in magnitude by $C\sqrt\epsilon$ times the input squared norm. For a signal of norm one obtained from a vector in the subspace at a cut and truncated to zero beyond that cut, the fit is exact through the cut since the subspaces are decreasing. The residual operator $R=I-L$ also preserves support strictly after the cut. To recall the estimate, for this signal $z$ set $S_i=\sum_{h=0}^{i-1}R^h z$ and use the input $k^{-1}\sum_{i=0}^{k-1} S_i$. We have $`\|S_i\|^2\le i`$ since $z$ and $R S_{i-1}$ are orthogonal. The prediction $z-S_k/k$ equals $(1-1/k)z$ up to the cut and has squared norm at most $1/k$ beyond. Taking $k=1+\lceil\epsilon^{-1/4}\rceil$ yields the relative $O(\epsilon^{1/4})$ discrepancy for the signed covariance through every cut. The same holds at the initial cut on the whole space. Subtract that signed initial block to obtain the claimed signing.

### Freezing the indices already split enough times

Start with one color containing all indices with weight one. At a stage with $r$ colors, where $r$ doubles at each step, an index in a given color has weight $\min(r,t_j)$. In each color duplicate the indices with $t_j\le r$ in both children without changing their weights. These form an initial segment. Split the other indices between the children and double their weights. The covariance already frozen, including $G_m$, serves as the initial covariance of the preceding argument. Use $`a_j=\sqrt r\,v_j`$ and space $W_j$ at the remaining positions of this color.

Assuming (4) so far, the needed leverage at each split is at most

~~~math
               6r\delta_j\le 6(rH+\beta^2/r)
~~~

by (3), the preceding prefix bound restricted to $W_j$, and $t_j>r$. This controls all cuts, since omitted indices do not alter a color's covariance and their spaces can only get smaller. Relative errors of the splits are therefore bounded by $C(rH+\beta^2/r)^{1/4}$. Summing this over the powers of two $r<t$ gives $O(\beta^{1/4}+\sqrt\beta)$ since $tH\le\beta$. Taking $\beta$ small verifies the induction by multiplying the relative factors. The duplication rule gives exactly the stated multiplicities.

## Fourier inversion with the congruences imposed in order

Put $J=P\Lambda_n$. This is a lattice, possibly of smaller rank than $d$ in the native case. Its sublattice $\Gamma_n$ is primitive since $T_n\subseteq M_n$ and $M_n$ is primitive in the kernel. The projection $\bar J$ of $J$ to $W_n$ has all sublattices of determinant at least one by optimality of $M_n$.

Let $Z=\sum_{j=m+1}^n b_jv_j$ with the actual biased bits, and let $N$ be an independent centered Gaussian of covariance $G_m$. The following estimate uses Euclidean quotient volume.

~~~math
     \ln\|\mathop{\mathrm{density}}(Z+N\bmod J)\|_\infty
          \le -\ln\det\Gamma_n+Cd+
                      C\sum_{j>m}t_j^{-1} e^{-c t_j}.                 \tag{5}
~~~

Here and throughout the Fourier argument the constants can be chosen uniformly for all sufficiently small $\lambda$.

The frequencies satisfy $`\xi^*J\subseteq2\pi\mathbb Z`$. In the span of $J$ they have weight $1/\det J$ on $2\pi J^\vee$, and off the span we use Lebesgue measure with factor $1/(2\pi)$ per dimension. Equivalently first assign an integer target for $`\xi^*\gamma/(2\pi)`$ on each member of a basis of $\Gamma_n$, with counting weight $1/\det\Gamma_n$. For fixed targets the remaining frequencies form a translate, in the free directions $W_n$, of the analogous frequency set of $\bar J$ with its usual measure. This follows by completing the primitive basis to a basis of $J$, and $\det J=\det\Gamma_n\det\bar J$.

Bound the absolute Fourier factor of a bit at argument $z$ by $`\exp(-\kappa\,\mathrm{dist}(z,2\pi\mathbb Z)^2/2)`$ with $\kappa\in(0,1)$ absolute, as follows directly by squaring the modulus. Apply Hölder over the colors, retaining the initial Gaussian in every color. In each color replace each nearest Gaussian by the sum over integer translates. Thus we need to sum and integrate exponentials of minus one half of

~~~math
       \xi^*G_m\xi+
               \kappa \sum_{j\in b}t_j(\xi^*v_j-2\pi z_j)^2 ,
                    \qquad z_j\in\mathbb Z .
~~~

The multiplicity $t/t_j$ ensures the right Hölder weights. The inversion is absolutely convergent because $G_m$ is positive definite.

Choose the basis of $\Gamma_n$ by successive primitive extensions through the $\Gamma_j$. Process the quadratic minimum in the following order. Start with no constraints. At each $j>m$ first impose the new targets on the basis extension for $\Gamma_j$. Then, if $j$ is in the color, insert the term of that bit. In computing these minima we use only the equalities assigned so far and leave the constraints from $\bar J$ to the final Gaussian integration.

**New lattice constraints.** Before the step the free directions are $W_{j-1}$. By (4) the quadratic matrix on this space is at least $(\kappa/2) C_j$. Write a frequency as the current minimizer plus $w\in W_{j-1}$, and set $z=C_j^{1/2}w$. The increase in the quadratic is at least $`(\kappa/2)\|z\|^2`$. As the new integer targets vary, the component of $z$ in the span of $C_j^{-1/2}L_j$ is prescribed by one point of a translate of

~~~math
                        2\pi(C_j^{-1/2} L_j)^\vee .
~~~

Indeed the projected new basis vectors form a basis of $L_j$. Each target vector gives a unique such point and conversely. The increase in the minimum is at least $\kappa/2$ times the squared norm of that point. Summing the exponential of minus half this increase over all new targets costs at most $C^{r_j}$, uniformly in earlier targets. This follows from the dual determinant bound above, Poisson centering and the [stable Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) at an absolute parameter after scaling by $e^{2\lambda}$.

**New bit term.** After the new constraints, the free directions are $W_j$. Let $\xi_0$ be the current minimizer, $a$ the projection of $v_j$ to $W_j$ and $D'$ the quadratic matrix on $W_j$. By (3)–(4),

~~~math
           \kappa t_j a^*(D')^{-1}a
                        \le 6t_j\delta_j\le C\beta .
~~~

The inverse is on the free space. Completing the square, the increase in the minimum is

~~~math
             \frac{\kappa t_j}{1+\kappa t_j a^*(D')^{-1}a}
                         |\xi_0^*v_j-2\pi z_j|^2 .
~~~

Hence summing the analogous exponential over $z_j$ costs at most $1+C e^{-c t_j}$ by the one-dimensional Gaussian bound, uniformly in all earlier choices.

**Final integration.** The remaining Gaussian has quadratic matrix at least $(\kappa/2)I$ on $W_n$ by (4) and $G_n=I$. Its integral over the translated frequencies for $\bar J$ is at most $C^{k_n}$ independently of the translate. Indeed dominate it by a translated isotropic Gaussian. Integrate its continuous directions directly. In the span of $\bar J$ use Poisson summation to center the sum, then Poisson inversion and the stable Gaussian estimate on $\bar J$.

Sum the exponential increments in reverse order. The uniform bounds multiply, with $k_n+\sum r_j=d$ by (2). The remaining frequency normalization is $1/\det\Gamma_n$. Finally take the geometric mean over the colors. This proves (5).

## From the smoothed density to the entire lattice excess

An atom of mass $p_0$ of $Z\bmod J$ gives density at least $p_0(2\pi)^{-d/2}/\sqrt{\det G_m}$ at its location after smoothing. The peak of the original full reading is at most this projected unsmoothed peak by conditioning on the first $m$ digits. The determinant identities are

~~~math
       \sqrt{\det G_m}=\frac{\det T_m}{\det T_n},
          \qquad \det\Gamma_n=\frac{\det M_n}{\det T_n}.
~~~

For the first, $P_m$ equals an invertible map applied to the orthogonal projection off $T_m$ in orthonormal coordinates. The first $d$ coordinate vectors together with the shifts of $Q$ form a unimodular basis at each width, so those $d$ projected vectors have volume $1/\det T_j$ at width $j$. Their volume ratio gives the absolute determinant of the map. The second identity is projection of $M_n$ off its primitive sublattice $T_n$.

Since $T_m=M_m$, (5) yields

~~~math
       A\ge B(n)-B(m)-Cd-C\sum_{j>m}t_j^{-1} e^{-c t_j} .             \tag{6}
~~~

Here $k_m\ge k_n$ was used to discard the favorable codimension change. For any fixed $\epsilon>0$ the last summands, including their constant, satisfy

~~~math
       C t_j^{-1} e^{-c t_j}
                    \le C' H e^{-c'/H}+\epsilon(\delta_j-H)
~~~

by making $\lambda$ sufficiently small. Indeed if $\sqrt{\delta_j-H}\le H$ then $t_j\ge\beta/(4H)$. Otherwise use $t_j\ge\beta/(4\sqrt{\delta_j-H})$ and the exponential decay. The choice of $\beta$ precedes this choice of $\lambda$.

Take $\epsilon=1/4$. Since $B(m)\le m\lambda$ and $d\le4\lambda\ell$, (6) gives

~~~math
    A\ge nH+\tfrac34(B(n)-nH)-C\lambda\ell-CnH e^{-c/H}.               \tag{7}
~~~

In obtaining (7) we used $B(m)\ge mH$ by Jensen on the fitting shifts of $Q$, since $F$ divides $Q$ and $H\le\lambda$.

## Recovering the initial width

We now compare with the [earlier-entropy bound (1)](all-earlier-entropies-and-the-full-common-measure-in-one-binary-reading.md). Write $\sigma=10^6s$ and $`D=n-\mathop{\mathrm{rank}}M_n(\sigma)`$. In the rest of the proof $s$ is sufficiently small that $\sigma<\lambda$. By nesting the gcd used in that bound is divisible by $F$. Thus $F$ has unit end coefficients after normalization, and its $H$ is at most $s$. We can decrease the measure term to $H$ there. For $H<s/512$, the elementary bound $A\ge B_u(n)/128\ge S/256$ already gives (1). We give the remaining comparisons for all $H$.

Put

~~~math
              X=A-nH+C_0 nH e^{-c_0/H} .
~~~

With suitable absolute constants we have

~~~math
                 D\ln(1/s)+\lambda\ell\ll X .                           \tag{8}
~~~

Indeed if $H\ge s/512$, choose $C_0,c_0$ so the correction covers the $O(n\sigma e^{-c/\sigma})$ error of the earlier-entropy bound and the error in (7). Taking the earlier length zero gives $X\gg D\ln(1/s)$. Next take earlier length $\ell-1$. The peak cost of that many bits is at least $B_u(\ell-1)/128\ge(\ell-1)\lambda/128$ by the [biased comparison](the-probability-of-completing-a-binary-tail-to-a-prescribed-residue.md#the-contribution-of-the-earlier-bits), since the minimizer at $\lambda$ was zero. The logarithmic peak loss in that bound is at most half this earlier peak cost, using $\ln(1+x)\le x$ on its actual cost. Since $H\le s\ll\lambda$, this gives $X\ge c\lambda\ell-CD$, proving (8). If $H<s/512$, use $X\ge S/512$. Here $(\ell-1)\lambda\le B_u(n)\le48S$, and the support bound at earlier length zero gives $D\ln(1/s)\ll S$.

Now $B_u(n)\le B(n)+u k_n\le B(n)+uD$ by the trial $M_n(\lambda)$. Combining (7) and (8),

~~~math
                     B_u(n)-nH\ll X .                                 \tag{9}
~~~

## Passing to support for the actual gcd

Here we verify the comparison with $E_F(n)$ and $S-nH$. We use the full gcd of $M_n(u)$, keeping the [recurrence upper bound (8)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space).

Write $M=M_n(u)$, $`k=n-\mathop{\mathrm{rank}}M\le D`$. For $i\ge0$ form the lattice

~~~math
                       V_i=M+TM+\cdots+T^i M
~~~

of shifted rows in width $n+i$, using $T$ for the polynomial variable. We have $`\ln\det V_i\le\ln\det M+u(\mathop{\mathrm{rank}}V_i-\mathop{\mathrm{rank}}M)`$. Indeed each increase is the log determinant of a projection of a shifted $M$ off the previous span, or smaller if additional saturation in the previous span occurs. The projection factors through an orthogonal quotient of that shifted $M$ and a contraction. Use optimality at $u$.

Every rank increase is at least one by the highest-degree comparison. At some $0\le i\le k$ the increase from $V_i$ to $V_{i+1}$ is exactly one, since otherwise codimension would become negative. At that stage $V_{i+1}=V_i+TV_i$. By the [consecutive shifts argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) the span of $V_i$ consists of all fitting multiples of its primitive gcd, which is exactly $F$. Both endpoints are used since $M$ uses both endpoints. All the rows of $V_i$ are relations. Its saturation in the ambient integer lattice still consists of relations. In the native case this follows from torsion freeness. In the prime case its index in the saturation is at most $\det V_i\le\exp(B_u(n)+uk)<p$ for small $s$, so is prime to $p$.

In particular $F(y)=0$ in the given model. With $f=\deg F\le k$ the saturation has the fitting shifts of $F$ as a basis. Their log volume in width $n+i$ is at most $B_u(n)+uk$. Thus

~~~math
           E_F(n-f)\le B_u(n)-nH+O(D),\qquad
               E_F(n)\le 2 E_F(n-f).
~~~

Here the excess is nonnegative, nondecreasing and subadditive by orthogonalization and Jensen, and $f\le n/2$. On the other hand the remainder modulo $F$ determines the reading, so the recurrence upper bound gives

~~~math
                    S-nH\le C(E_F(n-f)+D).
~~~

At length zero the earlier-entropy support bound gives $D\ln(1/s)\ll S-nH$. Hence the $O(D)$ errors can be absorbed. In particular $S-nH\ll B_u(n)-nH$, proving (1) by (9).

For completeness the reverse estimate uses the [early relation bound (3)](one-early-relation-and-the-entire-determinant-increase-at-all-later-widths.md#how-early-a-polynomial-suffices), namely $S\ge B_u(n)-C\lambda\ell$. Its proof applies unchanged to the native kernel. The quotient Gaussian count there only uses the span of the projected lattice and works also at smaller rank. Taking the earlier length $\ell-1$ in the support line of the earlier-entropy bound gives $S-nH\ge c\lambda\ell-CD$, since the earlier Shannon entropy is at least its peak cost. This proves $B_u(n)-nH\ll S-nH$ and completes the comparisons.

Finally the same (1) follows by monotonicity for every divisor as stated above. The exponential error is relevant when $nH$ is much larger than the support excess. No comparison here removes that error for the largest atom.
