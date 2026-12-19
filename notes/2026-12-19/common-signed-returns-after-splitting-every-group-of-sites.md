# Common signed returns after splitting every group of sites

At a slow multiplier we can divide the positions many ways without losing the growth measured by the Abel series. Even the **same** signed returns across a cut can be written separately in every color, with no overlap of the positions used by different colors.

## The finite statement

Take $n=2^j$, a prime $p$ of bit length $n^2$ and $x$ of order at least $n^2$ minimizing the number of binary sums in width $n$. Let $A(I)$ be the set of all subset sums of $x^i$ for $i\in I$, and $A=A([0,n))$, with integer sites throughout. Write

~~~math
  S=\ln|A|,\qquad s=S/n,\qquad T=\ln(1/s),\qquad
  Q_0=2S-\ln|A+x^n A|,\qquad R=(A-A)\cap x^n(A-A).
~~~

**Theorem 1.** Suppose $s$ is sufficiently small and $r$ is a power of two with $2\le r\le s^{-1/1000}$. Group the $n$ sites arbitrarily into groups of size $r$, allowing a last shorter group. There is a coloring, each color occurring once per full group and at most once in the last, such that for every color $I_a$,

~~~math
             \boxed{\displaystyle
          S-\ln|A(I_a)|\ll Q_0\,\frac{\ln(rT)}{T}.}                   \tag{1}
~~~

Moreover there is a set $B\subset R$ satisfying

~~~math
 \boxed{\begin{aligned}
     \ln|B|&\ge\ln|R|-C Q_0\,\frac{r\ln(rT)}{T},
     \\ B-B&\subseteq
       \bigcap_{a=1}^r\big((A(I_a)-A(I_a))
                      \cap x^n(A(I_a)-A(I_a))\big).
 \end{aligned}}                                                       \tag{2}
~~~

We will also prove $\ln|R|=Q_0+O(Q_0\ln T/T)$. Thus for $r=o(T/\ln T)$, the intersection in (2) retains $(1-o(1))Q_0$ in its log size. In particular one may use $r$ of order $\sqrt T$. For every retained difference and every color there are two signed words supported in that color giving the difference on the two sides of the cut. Different colors can use different signs.

The previous [one-per-group estimate](disjoint-binary-masks-retaining-the-entire-common-measure.md) allowed an error of the order of the whole two-block loss in (1). Here preserving the excess above the measure term is necessary to get (2).

## Notation and the two widths

We first prove (1) for an arbitrary nontorsion algebraic unit $\alpha$ in place of $x$, with no minimality restriction on this unit and no dyadic restriction on $n$. At the end the [ordinary lift](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) preserves the entire binary partition at the chosen prime through width $2n$.

Use the [shift lattices and projections](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept). For an integer set of sites $I$ let $\Lambda(I)$ be the integer relations among the powers on $I$. At threshold $v$ minimize

~~~math
         C_v(I)=\min_{M\subseteq\Lambda(I)}
                  \big((|I|-\mathop{\mathrm{rank}}M)v+\ln\det M\big).
~~~

Use the greatest-rank minimizing lattice $M_v(I)$ and Euclidean covolumes. An integer width denotes its initial interval of sites. Put $u=\ln\sqrt2$ and let $F$ be the full monic gcd of the rows of $M_u(n)$. Write $f=\deg F$, $H=\ln M(F)$ for log Mahler measure, $X=S-nH$ and $`D=n-\mathop{\mathrm{rank}}M_u(n)`$. The [two-block estimates (1) and (3)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md) give

~~~math
     1\le f\le D\ll X/T,\qquad E_F(n)\ll X,\qquad
             C_u(n)-nH\ll X,\qquad X\ll Q_0 .                        \tag{3}
~~~

Here $E_F(k)$ is the log volume of the first $k$ coefficient shifts less $kH$. For a monic multiple $L$ of the minimal polynomial with unit constant coefficient let $D_i^L$ be the log volume of the shifts fitting in width $i$, $P_i^L$ projection off their span in orthonormal coordinates, $Z_i^L=P_i^L[-1/2,1/2]^i$, $J_i^L=P_i^L\Lambda(i)$, and $V_i^L$ the volume of $Z_i^L$ modulo $J_i^L$. Use a further subscript $I$ on the bodies and volumes to restrict the input cube to sites in $I$ while keeping the full projection and the same quotient.

### A short final interval

Put $\lambda=e^{-T/4}$ and $C(i)=C_\lambda(i)$. We choose $m,q$ with $2m\le q<4m$ and a polynomial $Q$ of degree $d$ satisfying

~~~math
 \begin{aligned}
   (2\lambda)^{-1}\le q&\ll X\exp(0.28T),\qquad N=n-q\ge n/2,
            \\ C(q)&\ll X,\qquad C(q)-C(m)\ll X/T,\qquad d\ll X/T,
   \\ M_\lambda(q)&=\{\text{all fitting integer multiples of } Q\},
                   \qquad F\mid Q .
 \end{aligned}                                                       \tag{4}
~~~

Indeed let $\ell$ be the first width with nonzero minimizer at $\lambda$. By [the early width and codimension bounds (7)–(9)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#choosing-the-two-widths), $\ell\ll X/\lambda$. The proof of (7) only requires $s\le\lambda/96$ and has absolute implied constant. From $2\ell$ onward every coordinate is active. Its squared projection off the minimizing span is at most $2\lambda$, and the codimension $k_i$ satisfies $k_i\ll C(i)/T$ by (8) there.

Use $`m=2\ell\,4^a`$ for $0\le a<\lfloor T/64\rfloor$. Every endpoint $4m$ is $O(Xe^{0.28T})=o(n)$ and $4mH=o(X/T)$. Since $C(i)-iH$ is nondecreasing up to $n$ and $C(n)\le C_u(n)$, some interval has $C(4m)-C(m)\ll X/T$, and $C(4m)\ll X$. The positive codimensions are nonincreasing and $k_{2m}\le4\lambda m$, so $k_q=k_{q+1}$ somewhere in $[2m,4m)$. The consecutive-shift argument at the same link gives (4), including monicity and the unit constant term. The lower bound for $q$ follows by summing the squared projections at this width.

For $L=Q$ and for $L=F$ we have

~~~math
           0\le D_n^L-D_N^L\ll X/T.                                 \tag{5}
~~~

In fact $d\le m$ by the codimension bound at $2m$. We have $D_q^Q=C(q)-d\lambda$ and $D_m^Q\ge C(m)-d\lambda$ by the shift trial. For $Q$ the log shift volume has nonincreasing increments by orthogonalization, hence (5) follows by comparing the last $q$ increments to those from $m$ to $q$. For $F$ use $D_n^F\le nH+O(X)$ and concavity from width $f$, giving a difference $O(qH+q X/n)=o(X/T)$. All increments are nonnegative by the leading coefficient.

## Two requirements on one coloring

Call $[0,N)$ the prefix and $[N,n)$ the suffix. For each color we will use subsets $I$ of its prefix and $J$ of its suffix. We can discard sites when proving lower bounds.

Write $p_i$ for the columns of $P_n^Q$ and $b_i$ for those of $P_N^Q$. Let $l_i$ be the squared column norms of $P_N^F$, and put $a_i=l_i\ln(1/l_i)$ with zero value at zero. Put

~~~math
   G_i=\sum_{j=i}^{n-1} p_jp_j^\top,\qquad
          \Omega=\sum_{i\lt N}a_i .
~~~

For every interval of length at least $q$, the corresponding columns of $P_n^Q$ are an invertible linear transformation of the projection at the interval's own width. Indeed the columns annihilate the local shifts and any $d$ consecutive powers are a basis in the real remainder space. Thus $G_i$ is positive definite for $i\le N$. In any such interval, the leverage of each column is at most $2\lambda$ since the site belongs to a length-$`q`$ subinterval and the local shifts there have the active projection bound from (4). In particular

~~~math
    p_i^\top G_i^{-1}p_i\le 2\lambda,\qquad
    l_i\le\|b_i\|^2\le 2\lambda\qquad (0\le i\lt N).
~~~

The inequality for $l_i$ uses $F\mid Q$. We also have $\Omega\ll X$. In fact [the projection volume bounds (23)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) and their proof give

~~~math
 \begin{aligned}
     U_N-Cf&\le\Omega/2\le \ln\mathop{\mathrm{vol}} Z_N^F,
     \\ \ln\mathop{\mathrm{vol}} Z_i^F
        &\le U_i+O(f(1+\ln(1+X/f))) \qquad(i=N,n),
     \\ U_i&=\tfrac12\sum_{F(z)=0}
               \ln^+\left(\min(i,1/|\ln|z||)/f\right).
 \end{aligned}                                                       \tag{6}
~~~

Use multiplicities and interpret $1/0$ as infinity. The [radial estimate (7)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space) gives $U_n\ll X$. The error in (6) is $O(X\ln T/T)$ by (3).

We seek the following three prefix properties for each color, in positive semidefinite order. Use $\delta=C/T$ for some absolute constant, and $\mathcal L=\ln(rT)/T$.

~~~math
 \begin{aligned}
   \frac{1-\delta}{r}\mathbf 1_d
       &\preceq\sum_{j\in I} b_jb_j^\top
            \preceq\frac{1+\delta}{r}\mathbf 1_d,
   \\ \left|r\sum_{j\in I}a_j-\Omega\right|&\le\delta X,
    \\ G_N/r+\sum_{j\in I,\ j\ge i}p_jp_j^\top
       &\succeq (2r)^{-1}G_i\qquad(0\le i\le N).
 \end{aligned}                                                       \tag{7}
~~~

Here $\mathbf 1_d$ is the identity. In the suffix we require the Shannon entropy of the reading on $J$ with fair independent bits to satisfy

~~~math
                         h(J)\ge D_q^Q-O(X\mathcal L).                \tag{8}
~~~

Crucially groups may meet both parts. We first balance the prefix, then allow some groups to be recolored. We give both steps.

### Initial balance

Use the [paired row signing and simultaneous suffix construction (5)](disjoint-binary-masks-retaining-the-entire-common-measure.md#a-partition-with-one-of-every-color-per-group). Pad a short group with zeros and give all suffix sites zero rows. The static systems on the prefix are $b_i$ and the scalar $\sqrt{a_i/X}$. Add an artificial mass one to the scalar system, divided equally at every split. Its full squared norm is bounded by an absolute constant and each real squared entry is $O(\lambda)$ since $a_i\ll\lambda T$ and $X\gg T$. The system for cuts is $p_i$ in reverse order with initial covariance $G_N$, also divided equally at every split.

More explicitly, at the stage of $t$ colors normalize each static system in a part by its current covariance including any artificial mass. For the reverse sequence use the [linear fit through each cut](a-finite-gram-lower-bound-for-entropy-gained-at-every-stride.md#fitting-a-linear-signal-up-to-any-cut) starting with the artificial covariance $G_N/t$. Keep the artificial inputs and omit their outputs. As long as the covariances at each cut dominate $1/(2t)$ of the originals, the operator norms are bounded by two and squared row norms are $O(t\lambda)$. Pair the members of each group still in the part. Concatenate the rows for the two members and the three systems on separate input spaces. After absolute rescaling the row signing estimate at the cited links gives opposite signs in each pair with signed energy $O(\sqrt{t\lambda})$ on any unit input of each system. The static estimates follow immediately. For the fit, testing on a signal through a cut and averaging iterates of the residual contraction as in the cited construction costs $O((t\lambda)^{1/4})$ in relative error, uniformly in the cut. Artificial covariance is split exactly in half. The sum over the dyadic stages is $O((r\lambda)^{1/4})$, which closes the induction. This gives the first two bounds of (7) with error $o(1/T)$ and the last with $(1-o(1))/r$.

### Reserving groups with a bounded change of covariance

Use just the original three systems before splitting, concatenated on separate spaces, and rescale by an absolute constant so the row operator has norm at most one. For the scalar system one may simply use $\sqrt{a_i/X}$. Keep the reverse fit with its original artificial block. Let $A_g$ be the sum of outer products of these transposed rows for prefix sites in group $g$. Consider only groups meeting the suffix, padded with empty groups to a total of $q$. Thus

~~~math
       A_*=\sum_g A_g\preceq\mathbf 1,\qquad
             \mathop{\mathrm{tr}} A_*\ll qr\lambda .
~~~

We will independently propose each of these groups with probability $\rho=\beta/1000$, where $\beta=(rT)^{-6}$. Some proposals can be rejected so that, writing $M$ for the sum of the accepted matrices,

~~~math
        M\preceq\beta\mathbf 1,\qquad
        \mathbb E\#\{\text{rejections}\}\ll qr\lambda+
                                      q e^{-c\rho q}.                 \tag{9}
~~~

Here is a proof that avoids any factor for the dimension of the fit. Generate proposals by taking a uniform random permutation, independently drawing their number from $`\mathop{\mathrm{Bin}}(q,\rho)`$, and taking that many initial entries. Process at most $\lfloor2\rho q\rfloor$ proposals, rejecting any beyond that. The expected number beyond the cutoff is at most $q e^{-c\rho q}$ by the binomial tail bound.

Conditional on the number of proposals, start with $M=0$, $b=\beta/2$, and keep $M\prec b\mathbf 1$. Use the potential

~~~math
              \Phi(b,M)=\mathop{\mathrm{tr}}\big(A_*(b\mathbf 1-M)^{-1}\big).
~~~

Before each step increase $b$ by $8/q$ to $b'$ and write $L=(b'\mathbf 1-M)^{-1}$. Accept the next matrix $A_g$ if $`\mathop{\mathrm{tr}}(L A_g)\le1/2`$, adding it to $M$. On acceptance $L^{1/2} A_g L^{1/2}\preceq\mathbf 1/2$, so the new inverse is at most $L+2 L A_g L$ and the strict barrier holds. The conditional expected increase at the new barrier is at most

~~~math
        \frac4q\mathop{\mathrm{tr}}(A_* L A_* L)
                       \le\frac4q\mathop{\mathrm{tr}}(A_* L^2)
~~~

since at least $q/2$ choices remain. Increasing the barrier has already decreased the potential by at least $`(8/q)\mathop{\mathrm{tr}}(A_* L^2)`$, by integration. Thus the expected potential never exceeds $`2\mathop{\mathrm{tr}}A_*/\beta`$. The conditional probability of rejection is at most $4\Phi(b,M)/q$ by Markov. Summing over at most $2\rho q$ steps proves (9), since the final barrier is below $\beta$.

Recolor accepted groups arbitrarily and discard their prefix sites for purposes of (7). The loss in either static system is at most $O(\beta)$ in the normalized operator bound. The same holds at each cut in the reverse system relative to $G_i$. Indeed feed the original fit a signal with entries $p_j^\top z$ through the cut, including its artificial block signal, and zeros afterward. Its squared norm is $z^\top G_i z$ and the fit agrees exactly through the cut. The removed squared energy there is bounded by that on all the removed rows. Since $r\beta=o(1/T)$ this proves (7) for the retained prefix.

### Entropy after recoloring

Give each proposed group an independent uniform random permutation of the colors, used only if accepted. For a given color let $J'$ be its proposed suffix sites, including rejected groups for now. Each suffix site is selected with probability $\rho/r$, at most one site per group, independently between groups. Let $v=\sqrt\lambda$. We claim

~~~math
       \mathbb E C_v(J')\ge C(q)(1-O(\mathcal L)),\qquad
       \mathop{\mathrm{Var}} C_v(J')\ll vX.                             \tag{10}
~~~

The cost is nonnegative, increasing and submodular on sites by intersection and sum of lattices, as in the [proof before (11)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#before-saturation-in-the-prime-field). In a single group, conditional on any selection outside it, the gain from a subset is at most the sum of its singleton gains. Replacing independent choices within that group by the at-most-one rule with identical marginals therefore increases the expectation weakly. Starting with independent sites and replacing each group, apply [the thinning estimate (9)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#integrating-the-estimate) with $h=\lambda$ and $z=\ln(r/\rho)=O(\ln(rT))$. This gives the first bound. The cost of a whole group deletion in $J'$ is at most $v$ since at most one site was selected. The sum of these deletion costs is at most $C_v(J')$ by submodularity. The product variance inequality on groups, bounding conditional variance by the squared deviation from the value with that group deleted, therefore gives variance at most $v C_v(q)\le v(C(q)+dv)$ as asserted.

By Chebyshev, with probability tending to one every color has cost at least $C(q)-O(X\mathcal L)$, since $rv T^2/X=o(1)$. In each color rejections decrease the cost by at most $v$ times their total number. Its expected upper bound from (9) is $o(X/T)$, since $q\ll Xe^{0.28T}$, $v\lambda=e^{-3T/8}$, and $\rho q\ge e^{0.2T}$ for sufficiently large $T$ by (4). Markov's inequality gives a realization retaining this cost lower bound in every color. Take $J$ to be the accepted sites for that color. The [low threshold estimate (4)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#a-low-threshold-for-arbitrary-lists) bounds its fair-bit entropy below by $(1-O(\ln T/T))C_v(J)$, using Fourier inversion for the peak. Since $C(q)=D_q^Q+\lambda d$, this proves (8).

## Retaining the ordinary volume and the quotient volume

Fix a color with retained sets $I,J$. We show first that

~~~math
        \ln V_{n,I}^F\ge\ln V_n^F-O(X\mathcal L),\qquad
        \ln V_{n,I}^Q\ge\ln V_n^F+D_n^F-D_n^Q-O(X\mathcal L).         \tag{11}
~~~

For the first inequality, (7) gives the same static frame bound for the columns of $P_N^F$ indexed by $I$ because the row space is contained in that of $P_N^Q$. Write $Z$ for the product of this restricted matrix with its transpose. Whiten the matrix by $Z^{-1/2}$. Its squared column norms $l'_i$ satisfy

~~~math
              \frac{r l_i}{1+\delta}\le l'_i\le\frac{r l_i}{1-\delta}.
~~~

For a matrix with orthonormal rows the log volume of the projected unit cube is at least $\tfrac12\sum_i l'_i\ln(1/l'_i)$. Indeed squared maximal minors sum to one, with inclusion marginals $l'_i$ by Cauchy–Binet. Apply Jensen to the mean reciprocal absolute minor under these weights and bound each minor by the product of its column lengths. Thus, by (7) and $\sum l'_i=f$,

~~~math
 \begin{aligned}
      \ln\mathop{\mathrm{vol}} Z_{N,I}^F
        &\ge\tfrac12\ln\det Z+
                \tfrac12\sum_{i\in I} l'_i\ln(1/l'_i)
        \\ &\ge\frac{r}{2(1+\delta)}\sum_{i\in I}a_i-O(f\ln(2r))
        \\ &\ge\Omega/2-O(X\mathcal L).
 \end{aligned}
~~~

The change from $N$ to $n$ on these columns multiplies volume by $\exp(D_N^F-D_n^F)$, by the first $f$ power basis columns. Therefore (5)–(6) and $U_n-U_N\le(f/2)\ln(n/N)$ give a log volume deficit $O(X\mathcal L)$ compared to $Z_n^F$.

For nested symmetric convex bodies $B\subseteq A$ of dimension $f$, the ratio of their quotient volumes in the order $A,B$ is at most $`4^f\mathop{\mathrm{vol}}(A)/\mathop{\mathrm{vol}}(B)`$. Pack disjoint translates of $B$ centered in $A$, which fit in $2A$. Maximality covers $A$ by the translates of $2B$, and multiplication by two on the quotient increases volume by at most $2^f$. Apply this with $B=Z_{n,I}^F$ to obtain the first line of (11).

For the second line project the $Q$ space at $n$ onto the $F$ space, with kernel $W$. This sends $Z_{n,I}^Q$ onto $Z_{n,I}^F$ and $J_n^Q$ onto $J_n^F$. In the fibers the lattice is $K=J_n^Q\cap W$. The [lattice estimate in (14)–(15)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#passing-to-the-later-polynomial) gives

~~~math
     \ln\det K=D_n^F-D_n^Q,\qquad
     \#\big((y+K)\cap\sqrt d\,\mathbb B_d\big)
                              \le e^{O(d+D)}/\det K .
~~~

Here $\mathbb B_d$ is the Euclidean unit ball. These facts use the full lattices regardless of the mask.

The body $`Z_{n,I}^Q\cap\sqrt d\,\mathbb B_d`$ has volume at least $\exp(-O(X\mathcal L))$. Indeed after whitening the restricted columns of $P_N^Q$, the image of a uniform centered unit cube has second moment $d/12$ and density at most $e^{d/2}$ by the [cube section estimate](the-full-small-measure-constant-for-binary-sums-at-every-prime.md#volume-left-after-taking-residues). Thus the part in the ball has volume at least $e^{-O(d)}$. Undoing the whitening and changing to width $n$ are contractions with combined log determinant at least $-O(d\ln(2r)+X/T)$ by (5) and (7).

The central section in $W$ of this truncated body also has volume at least $\exp(-O(X\mathcal L))$, by integrating over the complementary projection of volume at most $e^{O(d)}$, subtracting a fixed point of a large section and halving. Lift each point of the half-sized base body modulo $J_n^F$ to the half-sized body upstairs, then add half this central section. The result stays in $Z_{n,I}^Q$, and the multiplicity bound for $K$ gives fiber volume at least $\det K\exp(-O(X\mathcal L))$ modulo $K$. Integrating as in the cited proof, and paying at most $f\ln2$ to halve the base, proves (11).

## From volume to ordinary words in a color

Here is the role of the cuts in (7). Let $P_I$ be the columns $p_i$ for $i\in I$ in increasing order, and let $P_J$ have the suffix columns for $J$. Use

~~~math
        W_i=G_N+\sum_{j\in I,\ j>i}p_jp_j^\top .
~~~

Then $W_i+p_i p_i^\top\succeq G_i/(2r)$ for $i\in I$. By the rank-one inverse formula and the leverage bound before (6), $p_i^\top W_i^{-1}p_i\ll r\lambda$. Form a lower unit triangular matrix $C_0$ and a matrix $B_1$ by

~~~math
    (C_0)_{ji}=-p_j^\top W_i^{-1}p_i\quad(j>i,\ i,j\in I),
                \qquad B_1 e_i=G_N^{1/2} W_i^{-1}p_i .
~~~

The sum of the squared entries below the diagonal in each column of $\binom{C_0}{B_1}$ is $p_i^\top W_i^{-1}p_i$. Also $P_I C_0=G_N^{1/2} B_1$. These matrix identities use the **whole** suffix only as a positive definite covariance.

Choose $Y_0$ uniformly in the image of $P_I[-1/32,1/32]^I$ modulo $J_n^Q$ and choose a measurable representative $v$ in this cube as in [the projected rounding argument (11)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#keeping-the-whole-projected-input-volume). The input differential entropy is at least $\ln V_{n,I}^Q-d\ln16$ by dilation. Apply the [triangular rounding theorem](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#the-matrix-rounding-theorem) to $(v,0)$ with matrix

~~~math
           \begin{pmatrix} C_0&0\\ B_1&\mathbf 1_d\end{pmatrix}.
~~~

The squared norm below the diagonal is below $67/3200$ for large $T$. Thus there are signs $a$ on $I$ with $v-a=C_0 z$ and $`\|B_1 z\|_\infty\le51`$. Take the first feasible sign choice in a fixed order.

Use independent fair signs $a'$ on $J$ and let $Y$ be the reading of the signs on $I\cup J$, with no other sites used. Its conditional entropy given $Y_0$ is $h(J)$ by the affine change between signs and bits. Its projection modulo $J_n^Q$ is determined by $Y$. The projection error

~~~math
        U=P_I(v-a)-P_J a'
             \quad\text{satisfies}\quad
           \mathbb E\|G_N^{-1/2}U\|^2\le (51^2+1)d ,
~~~

by the matrix identity and $P_JP_J^\top\preceq G_N$. Conditional on $Y$, the input $Y_0$ is $U$ plus a known translation reduced modulo the lattice. The conditional densities exist by translating pieces of the uniform input, and reduction cannot increase differential entropy with quotient volume. The Gaussian upper bound on differential entropy therefore gives

~~~math
       \mathsf h(Y_0\mid Y)\le\tfrac12\ln\det G_N+O(d)
                                  =D_q^Q-D_n^Q+O(d).
~~~

The identity uses the last $q$ columns and their power basis just as in (5). Adding the mutual information to $h(J)$ and applying (8) and (11) now yields

~~~math
  \ln|A(I_a)|\ge \mathsf H(Y)
        \ge D_n^Q+\ln V_{n,I}^Q-O(X\mathcal L)
        \ge D_n^F+\ln V_n^F-O(X\mathcal L).                           \tag{12}
~~~

By the [cell upper bound (5)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept), $S\le D_n^F+\ln V_n^F+f\ln2$. Thus (12) proves (1) with $X$ in place of $Q_0$, and (3) gives the stated result.

## Shared returns at a cut

Use (12) with $r=2$ once, regardless of the number of colors in the desired partition. Together with the cell upper bound this yields the quantitative formula

~~~math
                S=D_n^F+\ln V_n^F+O(X\ln T/T).
~~~

For any positive integer $k$, the cell argument with digit range $[0,k]$ dilates the projected body by $k+1$ and therefore

~~~math
             \ln|kA|\le S+O(X\ln T/T)+f\ln(k+1).                    \tag{13}
~~~

All these upper bounds transfer by reduction to the finite experiment since the ordinary support is preserved. In particular $A-A+A$ is a translate of $3A$, by complementing the bits. For a finite minimizing pair we have

~~~math
              |A|^2\le |R|\,|A+x^n A|\le |A-A+A|^2 .
~~~

For the first inequality take a largest fiber of the addition map on $A\times A$ and subtract one fixed pair in that fiber. The first-coordinate differences are distinct and belong to $R$. For the second choose one representative pair of each total, and add $(y,-x^{-n}y)$ for $y\in R$. The result lies in $(A-A+A)^2$ and determines both the total and the added pair. This proves the assertion on $\ln|R|$.

Start with $B=R$. For each color in turn, first set $C=A(I_a)$, then $C=x^n A(I_a)$. In either step we have $|B-C|\le|A-A+A|$ by the appropriate inclusion defining $R$ and complementation. The sum of $|B\cap(z+C)|$ over $z\in B-C$ is $`|B|\,|C|`$. Replace $B$ by a largest such intersection. This costs at most $O(X\mathcal L)$ in log size per step by (1), (12) and (13). The final differences belong to $C-C$ for every step, proving (2).

### A finite test for the positive series

At each ordinary minimizing pair let $r$ be the largest power of two at most $\sqrt T$, using $r=1$ when necessary. Take the minimum over groupings and then the maximum over admissible colorings of the log size of the intersection on the right of (2). Denote this number by $Z_j$. No particular choice of groups is needed to define it. Let $b_j=Q_0/(2S)$. Under failure of uniform exponential growth,

~~~math
        \left|\frac{Z_j}{2S}-b_j\right|
                    \ll b_j\frac{\ln T}{\sqrt T}.                     \tag{14}
~~~

Indeed this intersection lies inside $R$, and for the constructed coloring it contains at least $|B|$ differences. The same comparison holds if the two sides of the cut are grouped independently, with separate colorings chosen together. Apply (1) on each side and repeat the intersection argument.

Thus an upper bound for the Abel sums of $Z_j/(2S)$ suffices to prove uniform exponential growth. In fact [the two-block comparison (2)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md) would otherwise imply that $b_j$ has divergent sum, so (14) gives divergence with the same leading term as the Abel sums of $b_j$ as the argument increases to one.

For an equivalence one may set $Z_j=0$ when $s$ exceeds a sufficiently small absolute constant. With positive limiting rate the original $b_j$ are summable by concatenation and the comparison of ordinary widths. On the tested indices the upper bound by $\ln|R|$ and (13) give $Z_j/(2S)\ll b_j$. The outstanding estimate is summability of the common returns. Multiple representations of the same return do not themselves give a bound on their number.
