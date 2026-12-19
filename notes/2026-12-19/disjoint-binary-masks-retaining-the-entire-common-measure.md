# Disjoint binary masks retaining the entire common measure

Take a nontorsion algebraic unit $y$, or a nonzero residue of order at least $n$ at an odd prime of bit length $n$. For a set $I$ of positions in $[0,n)$ let $\mathcal A(I)$ consist of the ordinary subset sums of $y^i$ for $i\in I$. Use independent binary digits with arbitrary biases in $[1/4,3/4]$. Write $S(I)=\ln|\mathcal A(I)|$, $h(I)$ for the Shannon entropy of the reading and $A(I)$ for minus the logarithm of its largest mass. Use nats and put $S=S([0,n))$, $s=S/n$.

For the integer kernel $\Lambda$ of evaluation in width $n$ use the greatest-rank minimizer $M_t$ of

~~~math
 B_t=\min_{M\subseteq\Lambda}\big((n-\mathop{\mathrm{rank}} M)t+\ln\det M\big)
~~~

with covolumes taken in the spans. Let $F$ be the primitive positive-leading gcd of the rows of $M_u$ at $u=\ln\sqrt 2$. Put

~~~math
 H=\ln M(F),\qquad X=S-nH,\qquad \sigma=10^6s,\qquad
 D=n-\mathop{\mathrm{rank}}M_\sigma ,
~~~

where $M(F)$ denotes Mahler measure.

**Theorem.** Let $r$ be a power of two with $rs$ sufficiently small. Divide the positions arbitrarily into groups of $r$, allowing one smaller group. There is a partition into $r$ colors, distinct within every group, such that **each** color $I$ satisfies

~~~math
 \begin{aligned}
 S(I)&\ge nH+\tfrac12D\ln(1/(rs))-CD,
 \\ h(I)\ge A(I)&\ge nH-CD-CS\exp(-c/(rs)).
 \end{aligned}                                                       \tag{1}
~~~

All constants are absolute. The same partition works for all biases. Thus at a cost of at most $X$ in log support we can keep just one position in each full group. The groups may, for instance, be consecutive intervals, or sets of equal offsets in a stack of blocks.

For a random mask $J_\rho$ keeping each position independently with probability $\rho$ we have

~~~math
 \boxed{\displaystyle
 \mathbb E S(J_\rho)\ge\mathbb E h(J_\rho)
       \ge S-CX-CS\exp(-c\sqrt{\rho/s}).}                               \tag{2}
~~~

The expectation concerns the mask. The entropy is calculated with the mask known. At the dyadic minima the relative $X$ term has a summable weighted tail, as shown below.

## Two systems of vectors

We use the [comparison for the actual gcd](the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md#passing-to-support-for-the-actual-gcd) and the [projection argument](the-full-small-measure-constant-for-binary-sums-at-every-prime.md#the-projection-at-a-small-fixed-threshold). In particular $F$ is monic with unit constant term, $F(y)=0$, $0<H\le s$, $\deg F\le D$ and $D\ln(1/s)\ll X$. For the codimension use the [earlier entropy bound (1)](all-earlier-entropies-and-the-full-common-measure-in-one-binary-reading.md) at length zero. Its log measure at threshold $\sigma$ is at least $H$, so $X\ge(D/2)\ln(1/\sigma)-CD$. Here $M_\sigma\subseteq M_u$ by variational inclusion. The small threshold is active already at $\lfloor n/2\rfloor$ since its cost is at most $48S$ by the binary atom comparison. The argument excluding a cyclotomic factor vanishing at the residue applies at $\sigma$ since $\sigma$ is sufficiently small and $F$ divides the gcd there.

Let $P$ have orthonormal rows spanning the orthogonal complement of $M_\sigma$ and denote its columns by $p_i$. The projection argument gives

~~~math
 \|p_i\|^2\le2\sigma,\qquad J_0=P\Lambda\text{ is a lattice with }
 \det L\ge1\text{ for every sublattice } L\subseteq J_0 .                \tag{3}
~~~

The lattice may have rank less than $D$.

Take the real monic factor of $F$ formed by all its roots in the open unit disk with multiplicities. In the real polynomial quotient by this factor use the powers of the variable starting with $1$ as a basis. Let $T$ act by multiplication by the variable, $v$ represent $1$, and set

~~~math
 v_i=T^i v,\qquad G_i=\sum_{j\ge i}v_j v_j^\top,\qquad
 V=(v_0,\ldots,v_{n-1})=LP .
~~~

The factorization holds since every row of $M_\sigma$ is a multiple of $F$. The series converges since the spectral radius is below one, and each $G_i$ is positive definite since $T$ is invertible and $v$ cyclic. We have $|\det T|=e^{-H}$ by the unit constant coefficient. Thus $G_{i+1}=TG_i T^\top=G_i-v_i v_i^\top$ gives

~~~math
 v_i^\top G_i^{-1}v_i=1-e^{-2H}\le2s,\qquad
 \tfrac12\ln(\det G_0/\det G_n)=nH .                                  \tag{4}
~~~

## A partition with one of every color per group

Write $P_I$ for the indicated columns. We claim the simultaneous comparisons

~~~math
 \begin{aligned}
 (2r)^{-1}I_D&\preceq P_I P_I^\top\preceq(2/r)I_D,
 \\ (2r)^{-1}G_i&\preceq G_n/r+\sum_{j\in I,\ j\ge i}v_jv_j^\top
                                    \preceq (2/r)G_i
                         \qquad(0\le i\le n) .
 \end{aligned}                                                        \tag{5}
~~~

Pad the last group with zero sites if necessary. Split recursively. At $t$ parts assume (5) with $t$ in place of $r$. In each part pair off the remaining sites of each group arbitrarily. We will assign opposite signs to the members of a pair.

The first operator has rows $p_i^\top(P_I P_I^\top)^{-1/2}$ for the current part, operator norm one and squared row norms $O(t\sigma)$. For the second use the [linear fit through each cut](a-finite-gram-lower-bound-for-entropy-gained-at-every-stride.md#fitting-a-linear-signal-up-to-any-cut) on the $v_j$ of the part in reverse order, starting with a jointly fitted block of artificial sites of covariance $G_n/t$. Keep the inputs of this block and omit its outputs from the signing. Before omission the fit $L_0$ has $`\|I-L_0\|\le1`$. The real rows have squared norms $O(t\sigma)$ by (4), (5) and the formula for the fit. Give padded sites zero rows in both operators.

For each pair concatenate the rows of the two operators at its first member and the rows at its second member, using four disjoint input spaces. The resulting operator has bounded norm by Cauchy–Schwarz and squared row norms $O(t\sigma)$. Apply the [row signing estimate](a-finite-gram-lower-bound-for-entropy-gained-at-every-stride.md#a-signing-for-the-rows-of-a-bounded-operator) after constant rescaling. Test on each input space separately and subtract the signed sums for the two members. Thus for each original operator $U_0$ the absolute signed energy is bounded by $`C\sqrt{t\sigma}\|b\|^2`$ on every input $b$, with signs opposite in each pair.

For the first operator this directly controls the split. For the second take a unit linear signal $a$ through any cut including the artificial block, zero afterward. Put $R_0=I-L_0$, $S_j=\sum_{i=0}^{j-1}R_0^i a$. The vectors $R_0^i a$ for $i\ge1$ vanish through the cut, so $`\|S_j\|^2\le1+\|S_{j-1}\|^2\le j`$ for $j\ge1$. The input $b=k^{-1}\sum_{j=0}^{k-1} S_j$ satisfies

~~~math
 \|b\|^2\le k,\qquad L_0 b=a-S_k/k.
~~~

This output equals $(1-1/k)a$ through the cut and has energy at most $1/k$ afterward. Its signed energy uses only real sites. The signed energy of $a$ on those sites is therefore $O(k\sqrt{t\sigma}+1/k)$ for $k\ge2$. Choose $k=1+\lceil(t\sigma)^{-1/4}\rceil$. Give each child exactly half the artificial covariance. This proves relative errors $O((t\sigma)^{1/4})$ at every cut. Summing this geometric progression up to $r/2$ keeps all partial products between $1/2$ and $2$ for small $r\sigma$, closing the induction. Each split halves every padded group within each part, proving the color requirement.

The same argument with just the second operator and no pairing gives the suffix comparison for any list with positive definite initial covariance and small inclusive leverages. We use this version below.

## Rounding on one color

Fix a color of size $m$ and keep its original order, now numbered from $1$ to $m$. Put

~~~math
 \begin{aligned}
 Z&=P_I P_I^\top,\quad P'=Z^{-1/2}P_I,\quad J'=Z^{-1/2}J_0,\quad R=LZ^{1/2},
 \\ V'&=V_I=RP'=(w_1,\ldots,w_m),\quad B=G_n/r,\quad
 W_i=B+\sum_{k\ge i}w_kw_k^\top,\quad \eta=r\sigma.
 \end{aligned}
~~~

Now $P'$ has orthonormal rows, each column $p'_i$ has squared norm at most $4\eta$, and (3) holds for $J'$ since $Z\preceq I_D$. Equal readings on this color have equal projections under $P'$ modulo $J'$, by padding differences with zeros. By (4) and (5),

~~~math
 \theta_i=w_i^\top W_{i+1}^{-1}w_i\ll\eta,\qquad
 \tfrac12\ln(\det W_1/\det B)\ge nH-O(D).                             \tag{6}
~~~

Indeed the inclusive leverage $\theta_i/(1+\theta_i)$ is at most $4rs$.

Define a unit lower triangular matrix $C$ and a rectangular matrix $T_0$ by

~~~math
 C_{ji}=-w_j^\top W_{i+1}^{-1}w_i\quad(j>i),\qquad
 T_0 e_i=B^{1/2}W_{i+1}^{-1}w_i .
~~~

Then $V'C=B^{1/2}T_0$ and $`C^\top C+T_0^\top T_0=N=\mathop{\mathrm{diag}}(1+\theta_i)`$. For columns $i<j$ the term from row $j$ cancels the later rows together with $T_0$, since the latter use covariance $W_{j+1}$. Put $C_0=CN^{-1/2}$, $U_0=T_0N^{-1/2}$. Both are contractions, $`\|C_0e_i-e_i\|+\|U_0e_i\|\ll\sqrt\eta`$, and

~~~math
 \begin{aligned}
 C_0 C_0^\top&=(I+V'^\top B^{-1}V')^{-1},
 \\ P'C_0 C_0^\top P'^\top&=(I_D+R^\top B^{-1}R)^{-1}=:Q.
 \end{aligned}                                                       \tag{7}
~~~

The second identity follows by restricting the first to the row space of $P'$. Since $W_1=B+RR^\top$, (6) gives $\tfrac12\ln\det Q\le -nH+O(D)$. In particular

~~~math
 K=(P'C C^\top P'^\top)^{1/2},\qquad U=K^{-1}P'C,\qquad
 \ln\det K\le -nH+O(D)
~~~

by $N\preceq(1+O(\eta))I$.

The rows of $U$ are orthonormal and $`\|Ue_i\|\ll\sqrt\eta`$. To see the column bound first take a unit vector $z$ in the row space of $P'C_0$. Then $C_0 z$ belongs to the row space of $P'$ by (7), and hence

~~~math
 |z_i|\le|\langle C_0e_i,C_0 z\rangle|
           +|\langle U_0e_i,U_0 z\rangle|
       \le\|P'e_i\|+\|C_0e_i-e_i\|+\|U_0e_i\|\ll\sqrt\eta.
~~~

Passing to the row space of $P'C$ multiplies the coordinates by $\sqrt{1+\theta_i}$ and cannot shorten a vector.

Apply the [matrix rounding theorem](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#the-matrix-rounding-theorem) to

~~~math
 \begin{pmatrix} C & 0\\ U/(C_1\sqrt\eta)& I_D \end{pmatrix}.
~~~

The sum of squares below each diagonal entry is at most $O(\eta)+O(C_1^{-2})\le67/3200$ for a large absolute $C_1$ and sufficiently small $\eta$. For $z\in[-1/32,1/32]^m$ append zero auxiliary inputs. The first $m$ output signs $b$ then satisfy

~~~math
 P'(b-z)=KU C^{-1}(b-z)\in K[-51C_1\sqrt\eta,51C_1\sqrt\eta]^D.
~~~

Indeed the auxiliary signs have magnitude one and the auxiliary rounding errors at most $50$. The [volume after taking residues](the-full-small-measure-constant-for-binary-sums-at-every-prime.md#volume-left-after-taking-residues) of the projected input cube modulo $J'$ is at least $400^{-D}$, by (3) in the span of the lattice and the orthonormal rows of $P'$. The number of sign readings equals the number of binary readings since doubling is injective. The input volume is therefore at most $e^{S(I)}(102 C_1\sqrt\eta)^D\det K$. This proves the support assertion of (1).

## The largest probability on one color

The initial covariance $Q$ in (7) obeys a useful bound at every cut,

~~~math
 {p'_i}^\top\left(Q+\sum_{k>i}p'_k{p'_k}^\top\right)^{-1}p'_i\ll\eta.  \tag{8}
~~~

Indeed for every $z$ write $z=R^\top a+b$ with $b=Qz$ and $a=B^{-1}Rb$. Then $`\|b\|^2+a^\top B a=z^\top Qz`$. By (6),

~~~math
 |{p'_i}^\top z|\le2\sqrt\eta\|b\|
            +\sqrt{\theta_i}\left(a^\top B a+
                         \sum_{k>i}|w_k^\top a|^2\right)^{1/2}.
~~~

The sum under the radical is at most $`2\sum_{k>i}|{p'_k}^\top z|^2+2\|b\|^2`$ by orthonormality. This proves (8) by duality.

Apply the suffix partition following (5) to the $p'_i$ with initial covariance $Q$. Use $t$ new colors with $t$ dyadic and comparable to a sufficiently small absolute constant divided by $\eta$. By (8) each new color $b$ satisfies at every cut

~~~math
 Q+t\sum_{k>i,\ k\in b}p'_k{p'_k}^\top
          \succeq \tfrac12\left(Q+\sum_{k>i}p'_k{p'_k}^\top\right).
~~~

In particular at the end of the reverse scan the right side dominates $I_D/2$.

Project the independent bits under $P'$ modulo $J'$ and add an independent centered Gaussian of covariance $Q$. We detail the [Fourier inversion argument](the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md#fourier-inversion-with-the-congruences-imposed-in-order) here since only one lattice is needed. Use inversion for Euclidean quotient volume. A bit at frequency argument $a$ has absolute characteristic function at most $`\exp(-\kappa\,\mathrm{dist}(a,2\pi\mathbb Z)^2/2)`$ for an absolute $0<\kappa<1$, by squaring. Apply Hölder with exponent $t$ over the new colors, retaining the full Gaussian inside each integral. Majorize each nearest Gaussian by the sum over all integer targets. The integral for color $b$ now uses exponent minus one half of

~~~math
 \xi^\top Q\xi+\kappa t\sum_{i\in b}({p'_i}^\top\xi-2\pi z_i)^2,\qquad z_i\in\mathbb Z .
~~~

Insert the terms in reverse order, minimizing over unrestricted real $\xi$. If $\xi_0$ and $D_0$ are the preceding minimizer and quadratic matrix, completing the square increases the minimum by

~~~math
 \frac{\kappa t}{1+\kappa t{p'_i}^\top D_0^{-1}p'_i}
                |{p'_i}^\top\xi_0-2\pi z_i|^2 .
~~~

The denominator is bounded by (8) and the new suffix comparison. Summing the exponential of minus half this increase over $z_i$ costs at most $1+C e^{-ct}$ uniformly in earlier targets, by retaining the nearest integer and bounding the remaining Gaussian tails.

The final quadratic matrix dominates $\kappa I_D/2$. Its translated Gaussian integral on the dual frequencies is at most $C^D$, uniformly in the center. Indeed the continuous directions integrate directly. In the span of $J'$ the frequencies have weight $1/\det J'$ on $2\pi(J')^\vee$, so Poisson summation bounds the integral by a constant to the power $D$ times a centered Gaussian sum on $J'$. Apply (3) and the [stable Gaussian bound](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice).

Sum the targets in reverse order of insertion, then take the geometric mean. The smoothed density is at most $C^D\exp(C(m/t)e^{-ct})$. At the image of a largest reading it is at least $e^{-A(I)}(2\pi)^{-D/2}(\det Q)^{-1/2}$. Use (7), $m\le n/r+1$ and $ns\ge\ln2$ to obtain (1).

## Random erasure and covering by differences

Entropy $h$ is monotone and submodular. Indeed the gain from adding an independent bit is its mutual information with the new sum. Adding other independent summands first can only decrease that information by data processing. Write $f(p)=\mathbb E h(J_p)$. Differentiating the multilinear expectation gives

~~~math
 (1-p)f'(p)=\mathbb E\sum_{i\notin J_p}
       \big(h(J_p\cup\{i\})-h(J_p)\big)
 \ge \sum_I\mathbb E\big(h(J_p\cup I)-h(J_p)\big)
 \ge r(\min_I h(I)-f(p)).
~~~

The sum is over the original partition. Since $f'\ge0$, integration yields $f(\rho)\ge(1-e^{-r\rho})\min_I h(I)$. For sufficiently large $\rho/s$ choose $r$ dyadic comparable to $1/\sqrt{\rho s}$. Inserting (1) gives (2), and the bounded range of $\rho/s$ follows by increasing the constant. Also

~~~math
                \mathop{\mathrm{Var}}(h(J_\rho))\le S\ln 2 .              \tag{9}
~~~

Indeed the variance is bounded by the sum of expected conditional variances in each coordinate by the product variance inequality. These are bounded in sum by the expected sum of squared deletion losses of selected positions. Each deletion loses at most $\ln 2$, and their sum is at most $h(J_\rho)$ by submodularity.

There is also a covering conclusion with no exponential error. Write $\mathcal A$ for the full set. For each original color $I$,

~~~math
 \mathcal A\subseteq Z_I+\mathcal A(I)-\mathcal A(I),
             \qquad \ln |Z_I|\ll X .                                  \tag{10}
~~~

Indeed $\ln|2\mathcal A|\le nH+O(X)$, where $2\mathcal A$ denotes the sumset. Use the [recurrence upper bound (8)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space) for remainders modulo $F$, with digits in $`\{0,1,2\}`$. In that proof the cube containing all the thickened remainders changes from side two to side three before projection, costing just $\deg F\ln(3/2)$. Also $E_F(n)+D\ll X$ by the gcd comparison, with $E_F(n)$ denoting log volume of the first $n$ coefficient shifts minus $nH$. Take $Z_I$ maximal in $\mathcal A$ with pairwise disjoint translates of $\mathcal A(I)$. Then $|Z_I|\le|2\mathcal A|/|\mathcal A(I)|$ and maximality gives (10).

## At the ordinary dyadic minima

Use the [finite experiment](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#the-finite-experiment) at $n=2^j$, prime bit length $n^2$ and order at least $n^2$. Let $s_j$ be the least log support per bit. Every minimizing pair lifts to a unit preserving the binary partition, hence also every restricted partition and its probabilities. Use the parameters of that lift. By the [two-block estimate (1)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md),

~~~math
             X/n\ll s_j-s_{j+1}
~~~

for large $j$ with $s_j$ sufficiently small. Let $L_j$ be the supremum over minimizing pairs and biases of $1-\mathbb E h(J_{\rho_j})/(ns_j)$, with arbitrary densities $\rho_j$. Write $a_+=\max(a,0)$. Then at all such indices

~~~math
 \begin{aligned}
 s_j \big(L_j-C e^{-c\sqrt{\rho_j/s_j}}\big)_+&\ll s_j-s_{j+1},
 \\ \sum_{j\ge J}s_j \big(L_j-C e^{-c\sqrt{\rho_j/s_j}}\big)_+
       &\ll s_J-\lim_j s_j .
 \end{aligned}                                                        \tag{11}
~~~

The second line starts in the same small range and uses eventual monotonicity. The sum without weights up to $J$ starting in that range is $O(1+\ln(1/s_{J+1}))=O(1+\ln J)$ by the [degree estimate for the minima](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths).

In particular if $s_j\to0$, for each fixed $0<\epsilon<1$ one may keep positions independently at density $C_\epsilon s_j$. Outside $O_\epsilon(1+\ln J)$ indices through $J$ the log support retained is at least $(1-\epsilon)ns_j$ with probability at least $1-O_\epsilon(1/(ns_j))$, uniformly for every minimizing pair. Choose $C_\epsilon$ to make the exponential term at most $\epsilon/4$, omit indices with the positive part above $\epsilon/4$, and apply (9). Any finitely many initial indices with density above one use the full word.

The unweighted series of relative losses is still uncontrolled. The estimates give sparse masks with nearly all the log support at most scales in a hypothetical sequence tending to zero. They do not exclude such a sequence.
