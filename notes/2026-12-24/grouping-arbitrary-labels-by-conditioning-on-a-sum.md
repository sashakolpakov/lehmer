# Grouping arbitrary labels by conditioning on a sum

## A square root rank bound at every fixed power of the logarithm

Let $\alpha$ be a nontorsion algebraic unit and $q$ a positive integer tending to infinity. Put

~~~math
       L=\ln q,\qquad Z=L/\ln L,\qquad
       \beta=\alpha^q,\qquad b_Q=\ln M(\alpha^Q).
~~~

Here $M$ is Mahler measure on the minimal polynomial. Let $A\subseteq\mathbb Z/q$ have $t$ distinct labels, represented in $[0,q)$. Let $W\subseteq\mathbb Q(T)^A$ be a column space of dimension $d$ containing the column $`(\alpha^i)_{i\in A}`$ at $T=\beta$ after extension of scalars. Equivalently every Laurent polynomial row in its bilinear annihilator vanishes on that column at $\beta$. Use the [subspace height](the-height-of-a-space-containing-many-powers-at-one-specialization.md#a-bound-independent-of-the-degree-in-the-parameter) $h(W)$ given by the circle mean of the log Euclidean norm of its primitive integral Laurent tuple of maximal minors.

**Theorem.** For each fixed $C\ge10$ and sufficiently large $q$,

~~~math
   \boxed{\begin{gathered}
       b_q/q\ge L^{-C},\qquad L^{1/2}\le D\le L^C,\qquad
       t\le L^C,\qquad d\le D,\qquad h(W)\le D(\ln L)^C
       \\ \Longrightarrow\qquad 2t\le(1+o_C(1))D^2 .
   \end{gathered}}                                                     \tag{1}
~~~

There is no covering assumption on $A$. The idea is to add independent random sums to several labels. At a suitable length, knowing the total of the original labels leaves little information about the individual labels in the resulting noisy observations. Two tuples with this total therefore often differ coordinate by coordinate by shifts from one short list of generators. This gives groups of labels, and the [free coordinates of a grouping](sampling-additive-relations-between-labels.md#how-many-centers-remain-free) allow us to repeat the argument with a smaller rank parameter.

## The algebraic estimates for a grouping

Suppose (1) fails along a sequence with $2t\ge(1+\epsilon)D^2$ for a fixed $0\lt\epsilon\lt1$. We work with sets $I\subseteq A$ satisfying $`2|I|\ge(1+\epsilon/2)D^2`$ and $`|I|\ge t/2`$. For a set of shifts $\mathcal S\subseteq\mathbb Z/q$ let $`\Sigma_m(\mathcal S)`$ consist of all sums of at most $m$ signed members of $\mathcal S$, including zero and allowing repetitions. Write $`\Sigma_m`$ when the shifts are fixed.

Partition $I$ into nonempty groups $`I_c`$ with centers $`c\in I_c`$. Assume that every $i-c$ within a group belongs to $`\Sigma_w`$ with $w=\lceil L^C\rceil$ and $`|\mathcal S|\le L^{1/2}`$. Initially take singletons and no shifts. Project $W$ onto $I$ and take a row basis $`u_{bi}(T)`$ of the annihilator of this projection using signed primitive minors and zeros. Such a basis retains its rank at $\beta$, by the [projection and specialization estimate (8)](sampling-additive-relations-between-labels.md#how-many-centers-remain-free). Indeed the projection height is at most $`h(W)\lt b_q`$, so no nonzero primitive minor vanishes there.

Define

~~~math
       M_{bc}=\sum_{i\in I_c}u_{bi}(\beta)\alpha^{i-c},
                 \qquad a=\dim\ker M
~~~

over $\mathbb Q(\alpha)$. The kernel contains $`(\alpha^c)_c`$. Multiplying each group coordinate by its column $`(\alpha^{i-c})_{i\in I_c}`$ embeds the kernel into the specialized projection of $W$. Hence $1\le a\le d$, and $a=d$ for the initial grouping.

We will use two facts about this dimension.

* When every group has size at least $g\ge L^{1/4}$, one has $`a\ll_C D/\sqrt g`$.
* A grouping as above with $a=o(Z)$ is impossible.

Both facts apply independently of the number of groups. We use $`b_Q/Q\ge b_q/q`$ along divisors $Q\mid q$ by the scaling of absolute logarithmic height and the field degree comparison. We recall how the conclusions follow.

For the first fact choose $a$ free group coordinates. On their union the specialized projection contains each individual group column supported just on that group. Successive projections of the formal annihilator onto one group and passage to the kernel, by the same estimate (8), give admissible row spaces of total codimension at most $D$ and total height at most $h(W)$. Thus one group has codimension $r\le3D/a$ and height at most $3D(\ln L)^C/a$. If $a>10D/\sqrt g$, then $\binom{r+1}2$ is at most half its size eventually, and the height per label is at most $3(\ln L)^C/\sqrt g$. The size is bounded by a fixed power of the reciprocal of this last bound. Simultaneous approximation of the shifts compresses all group differences to within $Q/s$ of zero modulo a divisor $Q\ge\sqrt q$, after multiplication by a unit modulo $Q$, with $s=\lceil L^{10(2C+1)}\rceil$. Indeed use $\lceil 2sw\rceil$ boxes per shift and take a difference among the first $\lfloor\sqrt q\rfloor+1$ multiples, then divide the multiplier and modulus by their gcd. The height condition in the [integer stride lift (3)–(5)](arbitrary-rows-at-every-large-integer-stride.md#lifting-the-labels-without-a-primality-assumption) follows since the height is at most $L^{2C}$ and $`b_Q/Q\ge L^{-C}`$. That lift gives a contradiction.

For the second fact the [simultaneous compression and elimination argument](sampling-additive-relations-between-labels.md#compressing-the-shifts-and-the-free-centers) approximates all shifts, the free centers and at most one additional center. With $E=100(2C+1)$ and $s=\lceil L^{10E}\rceil$ one has $`s^{|\mathcal S|+a+1}\le\sqrt q`$ eventually. If all centers lie within words of length $w(2t+1)$ of free centers, the integer stride lift applies on $I$ with parameter $s/(2(1+w(2t+2)))$. Otherwise the additional center outside these words gives the nonzero determinant equation (10) there. Its two sets of weights are disjoint since each determinant uses at most $t$ group offsets of length at most $w$. The bounds in (11) there for the absolute exponents and integrated log coefficient sums are respectively at most $L^E Q/s$ and $L^E$, since the matrix has order at most $t\le L^C$ and $h(W)\le L^{2C}$. Thus $`8L^{2E}Q/\sqrt s\lt b_Q`$ permits both resultant comparisons in (12) there. In both cases the projected space contains a column of powers of one algebraic function up to fractional powers of $T$, with the required distinction among repeated exponents. Its height per label is at most $2(\ln L)^C/D$ eventually, $`|I|`$ is at most a fixed power of $D/(\ln L)^C$, and $`\binom{d+1}2\le(1-\epsilon/4)|I|`$ eventually. These contradict the [repeated exponent theorem (1) and its spanning conclusion](repeated-exponents-in-a-column-of-algebraic-powers.md#the-bound-with-a-fractional-power-of-the-parameter).

## A fixed number of labels together with the old shifts

Fix the integer $j=\lceil400C\rceil$. We need nonempty sets $V,V'$ with

~~~math
   \boxed{\begin{gathered}
      |jI+V|\le L^{10C} a^j |V|,\qquad |V'-V|\le2|V'|,
        \\ \ln|V'|\ll_C |\mathcal S|\ln L .
   \end{gathered}}                                                     \tag{2}
~~~

Take $N=\lceil L^{4C}\rceil$. There is a positive multiple $m\le L^{6C}$ of $N$ such that $`|\Sigma_{m+N}|\le2|\Sigma_m|`$, since more than $`\log_2 q`$ successive doublings are impossible. Put $`V=\Sigma_m`$. Use the same argument with step $m$ to find a positive multiple $m'\le L^{8C}$ of $m$ with $`|\Sigma_{m'+m}|\le2|\Sigma_{m'}|`$. Then $`V'=\Sigma_{m'}`$ satisfies the last two estimates, using $`|V'|\le(2m'+1)^{|\mathcal S|}`$.

It remains to prove the bound for $jI+V$. Solve for the nonfree group coordinates by Cramer's rule on independent rows of $M$, with common determinant $`D_0\ne0`$ of order $e$ at specialization. Use $`D_0=1`$ when $e=0$. For every $i\in I$, $`D_0\alpha^i`$ is a combination of the $a$ powers at free centers. Its coefficients are sums of products of $e$ entries $`u_{bi}(\beta)`$ times powers of $\alpha$ with exponents in $`\Sigma_{(t+1)w}`$ modulo $q$, by expanding the determinants and multiplying by the offset $\alpha^{i-c}$.

For each $s\in jI+V$ choose a representation and multiply the $j$ formulas. Absorb each wrap modulo $q$ by a power of $T$ evaluated at $\beta$. Thus $`D_0^j\alpha^s`$ is a combination over evaluated integral Laurent polynomials of

~~~math
         \alpha^v\prod_{c\ {\rm free}}(\alpha^c)^{n_c},
             \qquad v\in\Sigma_{m+N},\quad n_c\ge0,\quad\sum_c n_c=j ,
~~~

since $j(t+1)w\le N$ eventually. The matrix of coefficient lists with columns indexed by $s$ has rank $`R\le2|V|a^j`$. Its formal kernel is an admissible relation space on $jI+V$, since the common factor $`D_0^j`$ is nonzero.

Let $\rho(T)$ be the norm of the primitive minor tuple of the projected annihilator. On the circle each column has one-norm at most

~~~math
                      \big((2t)^{4(t+1)}\rho(T)^e\big)^j .
~~~

This follows by expanding at most $t!$ permutations, at most $t$ summands per matrix entry and at most $t$ free coordinates per formula. Use $R$ independent rows and Hadamard on each maximal minor. There are at most $q^R$ minors, and division by a common integral Laurent factor cannot increase the integrated log norm. The kernel height is thus at most

~~~math
      R\left(\tfrac12 L+4j(t+1)\ln(2t)+je\,h(W)\right)
                        \le R L^{5C}
~~~

eventually. The [height lower bound for admissible relations (3)](expressing-one-more-residue-class-by-several-translated-relations.md#height-and-specialization) gives a lower bound $`(|jI+V|-R)b_1`$ with $`b_1\ge L^{-C}`$. This proves (2).

## How much information remains after conditioning on the total

All random variables in the rest of the proof are finite. Write $\mathsf H$ for Shannon entropy in nats, $\mathsf I$ for mutual information and $\mathsf D$ for relative entropy. Fix constants $0\lt\kappa,\psi\lt1$ independent of $q$. Let $\mu$ be uniform on $I$. For positive integers $m,r$ let $`S_m`$ be a sum of $m$ independent $\mu$ draws and $`U_r`$ a sum of $r$ independent uniform draws from $V'$, independent of $`S_m`$. Include $`S_0=0`$. Define

~~~math
          h_{m,r}=\mathsf H(S_m+U_r)-\mathsf H(S_{m-1}+U_r).
~~~

This is the information about one designated draw carried by the sum. It lies in $`[0,\ln|I|]`$ and is nonincreasing in both indices by data processing, since each increment of either index adds independent noise.

There are positive integers $l,r$ bounded in terms of $C,\kappa,\psi$ alone such that

~~~math
                j(h_{l,r}-h_{jl+j,jr})\le
                              \tfrac14\kappa^j\psi\ln L .              \tag{3}
~~~

Indeed start at $(1,1)$ and iterate $(l,r)\mapsto(jl+j,jr)$. The sum of the left sides telescopes to at most $jC\ln L$, so more than $4jC/(\kappa^j\psi)$ steps suffice.

Take $j$ independent labels $`X_1,\ldots,X_j`$ with law $\mu$, put $`X=(X_i)_i`$ and write $`Y=\sum_i X_i`$. Add independent noises $`N_i`$ with common law $\nu$ of $`S_l+U_r`$, independent also of the labels. Let $`R=(X_i+N_i)_i`$ and $`N_*=\sum_i N_i`$. Then

~~~math
       \mathsf I(X;R)=j h_{l+1,r},\qquad
       \mathsf I(Y;Y+N_*)=\sum_{i=1}^j h_{jl+i,jr}
                                  \ge j h_{jl+j,jr}.
~~~

Take an additional independent uniform draw $U$ from $V$ and condition on $`T_0=Y+U`$. We claim

~~~math
                    \mathsf I(X;R\mid T_0)
                            \le \tfrac12\kappa^j\psi\ln L               \tag{4}
~~~

for all large $q$. Indeed $`\mathsf I(X;R\mid T_0)=\mathsf I(X;R)-\mathsf I(T_0;R)`$ by conditional independence given $X$. Also

~~~math
    \mathsf I(T_0;R)\ge \mathsf I(T_0;Y+N_*)
         =\mathsf I(Y;Y+N_*)-\mathsf I(Y;Y+N_*\mid T_0).
~~~

The last information cost is at most

~~~math
 \begin{aligned}
    \mathsf H(N_*-U)-\mathsf H(N_*)
      &=\mathsf I(U;N_*-U)
      \\ &\le \mathsf I(U;U'_1-U)
           \le\ln |V'-V|-\ln|V'|\le\ln2 .
 \end{aligned}
~~~

Here we subtracted $`T_0`$ in the conditional entropy and then dropped the conditioning. The variable $`U'_1`$ denotes any one uniform $V'$ draw in $`N_*`$. All remaining terms are independent of it and of $U$. This proves (4).

## One set of shifts for many groups

For $`x=(x_1,\ldots,x_j)\in I^j`$ let $`P_x`$ be the law of $R$ given $X=x$. For $s$ of positive probability let $`Q_s`$ be the law of $R$ given $`T_0=s`$. By (4),

~~~math
       \mathbb E\,\mathsf D(P_X\Vert Q_{T_0})
                          \le\tfrac12\kappa^j\psi\ln L .
~~~

For **any** $B\subseteq I$ with $`|B|\ge\kappa |I|`$, now condition the experiment on $X\in B^j$. Retain the same $`P_x,Q_s`$ as before conditioning. Since the event has probability at least $\kappa^j$ and the integrand is nonnegative, this last expectation in the restricted experiment is at most $\psi\ln L/2$.

Given $`T_0`$ in this restricted experiment, draw a second tuple $X'$ independently with the same conditional law as $X$. Write

~~~math
            F(g)=\sum_{z\in\mathbb Z/q}\sqrt{\nu(z)\nu(z-g)} .
~~~

In particular $0\le F\le1$ and $F(0)=1$. Using real Euclidean inner products of the square roots of probability vectors gives

~~~math
 \begin{aligned}
   \mathbb E\prod_{i=1}^j F(X_i-X'_i)
       &=\mathbb E\langle\sqrt{P_X},\sqrt{P_{X'}}\rangle
           =\mathbb E\big\|\mathbb E[\sqrt{P_X}\mid T_0]\big\|_2^2
       \\ &\ge \left(\mathbb E\langle\sqrt{P_X},\sqrt{Q_{T_0}}\rangle\right)^2
           \ge \exp\big(-\mathbb E\,\mathsf D(P_X\Vert Q_{T_0})\big)
           \ge L^{-\psi/2}.
 \end{aligned}                                                        \tag{5}
~~~

The first inequality uses Cauchy–Schwarz since each $`\sqrt{Q_s}`$ is a unit vector. For the second, apply Jensen first under $`P_x`$ to the exponential of $`\tfrac12\ln(Q_s/P_x)`$ and then over $`(X,T_0)`$. Thus, with $\tau=L^{-\psi}$, the probability of $`F(X_i-X'_i)\ge\tau`$ for every $i$ is at least $L^{-\psi/2}/2$ eventually, since on the complementary event the product is at most $\tau$.

Let $b$ be the largest number of $y\in B$ with $F(x-y)\ge\tau$ at any one $x\in B$. Given $`T_0=s`$, the tuple $X$ is uniform on the $`n_s`$ tuples $x\in B^j$ for which $`s-\sum_i x_i\in V`$, since the auxiliary draw is forced. The same holds independently for $X'$. Given $s$ and $X$, at most $b^j$ tuples $X'$ qualify in all coordinates. The probability of $`T_0=s`$ is $`n_s/(|B|^j |V|)`$. Hence

~~~math
      \tfrac12 L^{-\psi/2}\le
             \frac{b^j |jI+V|}{|B|^j |V|}
                    \le L^{10C}\left(\frac{a b}{|B|}\right)^j .
~~~

By the choice of $j$, for all sufficiently large $q$ this gives

~~~math
                         b\ge \frac{|I|}{a L^{1/10}} .                \tag{6}
~~~

In fact $(10C+\psi/2)/j\lt 1/20$, so the fixed factor $\kappa 2^{-1/j}$ causes no difficulty.

The same function $F$ works for all $B$. We give the short Fourier argument compressing all shifts with $F(g)\ge\tau$. Write $\chi$ for a character on $\mathbb Z/q$ and integrate uniformly over the dual group. The density

~~~math
              f(\chi)=\left|\sum_z\sqrt{\nu(z)}\,\chi(z)\right|^2
~~~

has integral one and $`\int f(\chi)\mathop{\mathrm{Re}}\chi(g)=F(g)`$ by orthogonality. It is bounded by the size of the support of $\nu$, so

~~~math
           \int f\ln f\le l\ln |I|+r\ln|V'|
                        \ll_{C,\kappa,\psi}(1+|\mathcal S|)\ln L .
~~~

Choose a maximal subset $\mathcal S'$ of these shifts having no nontrivial relation with coefficients in $`\{-1,0,1\}`$. Every eligible shift belongs to $`\Sigma_{|\mathcal S'|}(\mathcal S')`$, by maximality. For the size bound use the product

~~~math
                 P(\chi)=\prod_{g\in\mathcal S'}
                         (1+\tfrac12\tau\mathop{\mathrm{Re}}\chi(g)).
~~~

It has integral one since every nonconstant term integrates to zero by the choice of $\mathcal S'$. Nonnegativity of relative entropy and $\ln(1+u)\ge u-u^2$ for $`|u|\le1/2`$ give $`\int f\ln f\ge\int f\ln P\ge|\mathcal S'|\tau^2/4`$. This is the entropy proof of Chang's bound. Thus

~~~math
                |\mathcal S'|\ll_{C,\kappa,\psi}
                        L^{2\psi}(1+|\mathcal S|)\ln L .              \tag{7}
~~~

Starting with $B=I$, choose a maximizing $x$ for (6), remove its group of $b$ neighbors including $x$, and repeat on the remainder while $`|B|\ge\kappa |I|`$. This covers at least $`(1-\kappa)|I|`$ by disjoint groups of size at least (6). Every difference from the new center belongs to $`\Sigma_{|\mathcal S'|}(\mathcal S')`$ by evenness of $F$. All groups use the same new shifts.

## Iterating the rank decrease

Set

~~~math
       R_0=\lceil\log_2 C\rceil+3,\qquad
       \kappa=\epsilon/(8R_0),\qquad \psi=1/(100R_0).
~~~

Begin with $`I_0=A`$ and the singleton grouping. Apply the preceding construction $`R_0`$ times, keeping the covered set $`I_{i+1}`$ at step $i$ with its new grouping. We have

~~~math
      |I_i|\ge(1-\kappa)^i t\ge(1-\epsilon/8)t,\qquad
      2|I_i|\ge(1+\epsilon/2)D^2 .
~~~

Starting with no shifts, (7) gives at most $`L^{i/(2R_0)}`$ shifts at step $i$, by induction for all sufficiently large $q$. This is at most $L^{1/2}$, and the word lengths are at most $w$. Hence all the algebraic estimates apply at every step.

Write $`a_i`$ for the kernel dimension at step $i$. Since $`a_i\le D`$, the lower bound $`g=|I_i|/(a_i L^{1/10})`$ for the new group size exceeds $L^{1/4}$ eventually, using $D\ge L^{1/2}$. The first compression fact gives

~~~math
            a_{i+1}\ll_C D\sqrt{\frac{a_i L^{1/10}}{|I_i|}}
                     \ll_C \sqrt{a_i}L^{1/20}.
~~~

Consequently $`a_{i+1}\le\sqrt{a_i} L^{1/10}`$ eventually. From $`a_0=d\le L^C`$ it follows that

~~~math
                   a_{R_0}\le L^{C2^{-R_0}+1/5}=o(Z).
~~~

This contradicts the second compression fact and proves (1). The argument allows any fixed power of $\ln q$ in the hypotheses. It gives no uniform estimate when that power grows with $q$.
