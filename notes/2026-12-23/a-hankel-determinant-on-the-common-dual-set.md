# A Hankel determinant on the common dual set

## A determinant bound on average

Choose an $n^3$-bit prime $p$ and a multiplier $x$ of order at least $n^3$ minimizing the number of distinct ordinary binary sums on the first $n$ powers over all such pairs. Write

~~~math
 A_v=\sum_{j=0}^{v-1}\{0,x^j\},\quad S_v=\ln|A_v|,\qquad
 A=A_n,\quad S=S_n,\quad s=S/n,\quad Z=2S-S_{2n}.
~~~

Take $n$ sufficiently large and $s$ sufficiently small. Use the [common dual set](one-dual-set-for-all-linear-readings-of-a-binary-word.md#simultaneous-tests-on-additive-frequencies) $`D=D_1`$ at the binary alphabet. Its data include a width $w$ with $0\le n-w\le k+1$, an integral polynomial $G$ of degree $k\ge1$ and a real $k$ by $w$ matrix $U$ whose rows span the recurrence space for $G$. The [coordinates](one-dual-set-for-all-linear-readings-of-a-binary-word.md#a-fixed-set-of-coordinates) on the columns are

~~~math
     U_i=c_i u_i,\qquad \|u_i\|_2=1,\qquad
     \sum_i c_i u_i u_i^{\mathsf T}=I_k,\qquad c_i>0,\quad\sum_i c_i=k.
~~~

In particular $U[0,1]^w$ lies in the Euclidean ball of radius $\sqrt k$, by Cauchy–Schwarz applied to every unit linear functional.

Let $`D[h]=\bigcap_{j=0}^h x^{-j}D`$ for $0\le h\le n$. For $\xi\in D[n]$, let $`t_j`$ be the representative of $\xi x^j/p$ modulo one in $[-1/2,1/2)$ for $`0\le j<n+w`$. Put

~~~math
           T_\xi=(t_{i+j})_{0\le i,j\lt w},
           \qquad U^{\mathsf T}L_\xi U=T_\xi .
~~~

The real symmetric $k$ by $k$ matrix $`L_\xi`$ exists and is unique. Indeed every column and every row of $`T_\xi`$ satisfies the recurrence $G$ by membership in $D[n]$, and $U$ has full row rank.

For a real matrix $L$ with singular values $`\sigma_i(L)`$ define

~~~math
        \Phi(L)=\sum_i\ln\max(1,\sigma_i(L)).
~~~

For $L$ with at most $k$ rows, $\frac12\ln\det(I+LL^{\mathsf T})$ lies between $\Phi(L)$ and $\Phi(L)+\frac k2\ln 2$.

**Theorem.** For some absolute $\delta>0$, writing $\epsilon=s^\delta Z$, one has $k\ll\epsilon$ and

~~~math
 \boxed{\displaystyle
          \mathbb E_{\xi\in D[n]}\exp(-\Phi(L_\xi))
                      \le \exp(-Z+O(\epsilon)).}                        \tag{1}
~~~

The average is uniform on distinct frequencies. For every fixed $`0<\theta<1`$, at most a fraction $\exp(-\theta Z+O(\epsilon))$ have $`\Phi(L_\xi)\le(1-\theta)Z`$. Since $k\ge1$, the loss $Z$ must tend to infinity as $s\to0$. In particular it would suffice for uniform growth to prove a lower bound $\exp(-\theta Z/2)$ on that fraction at some minimizing input at each sufficiently large small-rate length. No regularity at later lengths is assumed in (1).

In fact one can replace $`L_\xi`$ by **any real matrix** $L$ satisfying

~~~math
      (U^{\mathsf T}L U)_{ij}\equiv\xi x^{i+j}/p\pmod1
                     \qquad(0\le i,j\lt w).                              \tag{2}
~~~

Choices can vary with the frequency. The proof also gives a covering estimate on every prefix.

## A uniform estimate for shifts in the dual set

Use the lift of an additive frequency $\eta$ to the coset

~~~math
     \mathcal P_\eta=\{z\in\mathbb R^k:
          (U^{\mathsf T}z)_i\equiv\eta x^i/p\pmod1
                          \quad(0\le i\lt w)\}.
~~~

Every such coset is nonempty and belongs to $\mathbb R^k/\Delta^\vee$ with $\Delta=U\mathbb Z^w$ a full lattice. The [Gaussian formula (1), (7)](one-dual-set-for-all-linear-readings-of-a-binary-word.md#a-gaussian-and-a-set-with-a-phase-bound) gives, with the exponent in $\epsilon$ decreased if necessary,

~~~math
 \begin{aligned}
           W(\eta)&=\sum_{z\in\mathcal P_\eta}e^{-\pi\|z\|_2^2},
   \\ \sum_{\xi\in\mathbb F_p}W(\xi)W(x^h\xi)W(y\xi)
                &\le \frac{p\exp(O(\epsilon))}{|A+x^h A+yA|}
                   \qquad(y\in\mathbb F_p).
 \end{aligned}
~~~

The same upper bound holds on translating the Gaussian centers independently in $\mathbb R^k$. Indeed summation takes place on a lattice of triples of lifts, and a translate has Gaussian mass at most the centered value by Poisson summation.

We need a version with large balls. Define $`C_R=\{\eta:\mathcal P_\eta\cap B(0,R\sqrt k)\ne\varnothing\}`$ with $R\ge1$. Every frequency in $D$ has a representative $z$ in $`\{\|U^{\mathsf T}z\|_1\le k\}`$. As proved in the same [Gaussian estimate](one-dual-set-for-all-linear-readings-of-a-binary-word.md#a-gaussian-and-a-set-with-a-phase-bound), that body is covered by $\exp(O(k))$ translates of $B(0,\sqrt k)$. Covering $B(0,R\sqrt k)$ analogously costs $\exp(O(k\ln(2R)))$. On each ball the indicator is bounded by $\exp(\pi k)$ times the corresponding translated Gaussian. This gives

~~~math
       \#\{\xi\in D[h]:y\xi\in C_R\}
       \le \frac{p\exp(O(\epsilon+k\ln(2R)))}{|A+x^h A+yA|}.            \tag{3}
~~~

Here we retained just the first and last membership conditions of $D[h]$.

Let $`F_R(\xi)`$ be the maximum, over centers $z\in\mathbb R^k$, of the number of **distinct** $a\in A$ for which $`\mathcal P_{\xi a}`$ meets $B(z,R\sqrt k)$. Fixing one such $a$ and subtracting its lift from all the others gives

~~~math
          F_R(\xi)\le\sum_{y\in A-A} \mathbf 1_{C_{2R}}(\xi y).
~~~

Write $`Q_h=2S-S_{n+h}`$. Then $`Z\le Q_h\le S`$. By the [moment on every translate (1)](the-abel-sum-from-perturbing-one-slope-by-a-binary-word.md#a-moment-on-every-translate) there is a constant $\rho>0$ such that, with $`L(y)=|A|^2/|A+yA|`$,

~~~math
         \sum_{y\in A-A} L(y)^{1-s^\rho}
                      \le \exp(S+O(\epsilon)).
~~~

Here and below we decrease $\delta$ when needed. To pass from $A$ to $A-A$, apply the [many-summand bound (4)](the-abel-sum-from-perturbing-one-slope-by-a-binary-word.md#a-height-estimate-using-many-summands) to $A-A$ itself. For clarity, the lifts of $y\in A-A$ with $`\ln L(y)\ge t>C_0s^\eta Z`$ have height at most $S-t+O(s^\eta Z)$ for an absolute $\eta>0$. They agree with the signed readings at the winning unit by clearing one signed denominator and using the norm test as in [the moment proof](the-abel-sum-from-perturbing-one-slope-by-a-binary-word.md#the-high-moment-on-the-prime-cycle). Hence the log size of their $m$-fold sumset is at most $S+O(s^\eta Z\ln(2m))$, using the alphabet estimate at $2m$. The identical tail integration, with $m=\lceil2s^{-\rho}\rceil$ and $\rho$ sufficiently small, proves the claim.

Now $A+x^h A$ contains $`A_{n+h}`$, so

~~~math
 \frac{e^{2S}}{|A+x^h A+yA|}
     \le \min(e^{Q_h},L(y))
     \le e^{s^\rho Q_h} L(y)^{1-s^\rho}.
~~~

By the [all-shifts estimate (3)](one-dual-set-for-all-linear-readings-of-a-binary-word.md#no-loss-per-intervening-delay), $`\ln|D[h]|=\ln p-S_{n+h}+O(\epsilon)`$. Summing (3) over $y$ and dividing by $`|D[h]|`$ proves

~~~math
    \boxed{\displaystyle
        \mathbb E_{\xi\in D[h]} F_R(\xi)
          \le \exp\big(S_{n+h}-S+s^\rho Q_h+
                          O(\epsilon+k\ln(2R))\big).}                   \tag{4}
~~~

Decrease $\delta$ to have $\delta\le\rho$. At $h=n$, the term $`s^\rho Q_h`$ is absorbed by the error.

## A shorter interval without the full-length loss

For $1\le l\le h\le n$ define $`F_{R,l}`$ by using $`A_l`$ in place of $A$ in $`F_R`$. Then

~~~math
     \boxed{\displaystyle
        \mathbb E_{\xi\in D[h]} F_{R,l}(\xi)
                    \le \exp\big(S_{n+h}-S+
                              O(\epsilon+k\ln(2R))\big).}             \tag{5}
~~~

In particular the error involves $Z$ even if $`Q_h`$ is much larger. It suffices to prove this for $l=h$.

Put $`a=S_{n+h}-S`$. By taking a largest fiber in $`A_h+x^h A`$ and subtracting one representative we have

~~~math
     e^{S_h-a}\le |x^{-h}(A_h-A_h)\cap (A-A)|
                     \le |x^{-n}(A-A)\cap(A-A)|\le e^{Z+O(\epsilon)}.
~~~

For the last inequality use the following bound in either the prime cycle or its winning algebraic lift,

~~~math
    |x^{-n}j(A-A)\cap j(A-A)|
          \le |(2j+1)A|^2 e^{-S_{2n}}
          \le e^{Z+O(s^\eta Z\ln(2j))}\qquad(j\ge1).
~~~

Here one may take $\eta>0$ sufficiently small. This is the [overlap comparison (7)](two-products-of-adjacent-block-overlaps-and-the-abel-sum.md#growth-of-each-factor-under-addition) with the same injection. For each output choose one pair $(u,v)$ with value $u+x^nv$. Add $(x^nq,-q)$ for each $q$ in the intersection. The pair so obtained determines the original output, and then $q$. Both coordinates lie in translates of $(2j+1)A$.

Every fiber of adding $`j A_h`$ and $`x^h A_{n-h}`$ has size at most this last intersection bound. Indeed differences of the second coordinates belong to $`x^{-h}j(A_h-A_h)\cap(A-A)`$, contained in the indicated intersection. Take $`A_0=\{0\}`$. As the sumset lies in $jA$, we obtain

~~~math
      \ln|j A_h|
         \le S-S_{n-h}+Z+O(s^\eta Z\ln(2j))
         \le S_h+Z+O(s^\eta Z\ln(2j)).                                 \tag{6}
~~~

This also holds in the lift.

Write $`g(y)=\ln|A+yA|-S`$. Apply the same many-summand bound to the lifts of $`y\in A_h-A_h`$ with $g(y)\le v$. For $`0\le v<S-C_0s^\eta Z`$ their heights are at most $v+O(s^\eta Z)$ by the same argument. At $m=\lceil 2s^{-\rho}\rceil$, their $m$-fold sum has log size at most $`S_h+Z+O(s^\eta Z\ln(2m))`$ by (6). Thus, using $`S_h\le a+Z+O(\epsilon)`$ and $Z/m\ll\epsilon$,

~~~math
  \#\{y\in A_h-A_h:g(y)\le v\}
           \le\exp\big(v+(a-v)/m+O(\epsilon)\big).                   \tag{7}
~~~

For $`g(y)\ge S-C_0s^\eta Z`$ the total contribution to $`\sum_{y\in A_h-A_h} e^{-\max(a,g(y))}`$ is at most $\exp(O(\epsilon))$ by $`|A-A|\le e^{S+O(\epsilon)}`$. On the remaining elements use (7) at $a$ for $g(y)\le a$, and at the upper endpoints of the unit bins above $a$ for the rest. Truncate each test just before the cutoff if necessary. The resulting geometric series has ratio $e^{-1/m}$, so its log cost $O(\ln(2m))$ is absorbed in $O(\epsilon)$ since $1\ll s^\eta Z$ and we take $`\delta<\eta`$. This proves

~~~math
            \sum_{y\in A_h-A_h}e^{-\max(a,g(y))}
                           \le \exp(O(\epsilon)).
~~~

Using $`|A+x^h A+yA|\ge e^{S+\max(a,g(y))}`$ in (3) and summing as before proves (5).

## Covering and singular values

For each $\xi$ use any real lifts $`z_j\in\mathcal P_{\xi x^j}`$ for $`0\le j<l`$. Let $`N_\xi`$ be the number of Euclidean balls of radius $\sqrt k$ needed to cover the sums $`\sum_j b_jz_j`$ over binary vectors, or just over one chosen representative per element of any nonempty $`B\subseteq A_l`$. Since each sum belongs to $`\mathcal P_{\xi y}`$ for the corresponding $y$, we have $`|B|/N_\xi\le F_{1,l}(\xi)`$. The representatives, lifts and $B$ itself can depend on $\xi$. Thus (5) gives

~~~math
         \mathbb E_{\xi\in D[h]}\frac{|B|}{N_\xi}
                            \le \exp\big(S_{n+h}-S+O(\epsilon)\big).
                                                                         \tag{8}
~~~

For a fixed $B$ of size $`\exp(S_h-O(\epsilon))`$ at $l=h$, the log threshold for $`N_\xi`$ is therefore $`S_h+S-S_{n+h}`$ up to $O(\epsilon)$, allowing exceptional probabilities exponentially small in the shortfall.

For the square matrix in (2), use $l=w$, $`B=A_w`$, $`z_j=L U_j`$ and $h=n$. The possible sums lie in $L B(0,\sqrt k)$. A maximal family separated by more than $\sqrt k$ in this ellipsoid covers it at radius $\sqrt k$. Disjoint balls of half that radius about the centers fit in the ellipsoid of semiaxes $`2\sqrt k\max(1,\sigma_i(L))`$ in the left singular directions, by the triangle inequality after scaling. Thus

~~~math
        N_\xi\le 4^k\exp(\Phi(L)).
~~~

Since $`S_w=S+O(\epsilon)`$, (8) proves (1).

It also follows from (4) by the same covering that for $0\le h\le n$ and any lifts satisfying (2),

~~~math
     \mathbb E_{\xi\in D[h]}e^{-\Phi(L)}
                    \le \exp(-(1-s^\rho)Q_h+O(\epsilon)).
~~~

Such lifts always exist. For $\xi$ arbitrary, extend the first $k$ prescribed phases modulo one from any real representatives by the monic recurrence $G$. The residues of the extended sequence are the required ones since $G(x)=0$. Its Hankel matrix through index $2w-2$ yields (2) by factoring through $U$.

The argument gives lower bounds on typical singular value products. We do not have an upper bound forcing their violation.

## An upper bound using an arbitrary mask

There is a deterministic consequence involving just the original algebraic recurrence and one short binary count. Fix $1\le h\le n$. Use a second copy $\widetilde U$ of the [Lewis coordinates](one-metric-for-all-alphabets-and-all-images.md#the-common-metric) for the **same** $G$, now on $w+h$ positions, and let $`\widetilde c_i`$ be its weights. For $`0\le j<h`$ let $`B_j`$ be the unique real $k$ by $k$ matrix with

~~~math
       U^{\mathsf T} B_j z=
              ((\widetilde U^{\mathsf T}z)_{j+i})_{0\le i\lt w}
                         \qquad(z\in\mathbb R^k).
~~~

The sliding window satisfies $G$, giving existence and uniqueness. Form the positive semidefinite matrix

~~~math
                   K_{ij}=\mathop{\mathrm{tr}}(B_i^{\mathsf T}B_j)
                                    \qquad (0\le i,j\lt h).
~~~

It has $`K_{jj}\le k`$. For any list of sites $I\subseteq[0,h)$ the principal matrix $`K_I`$ has rank

~~~math
              r_I=\dim_{\mathbb Q}\mathop{\mathrm{span}}
                     \{T^j\bmod G:j\in I\}\le k .
~~~

Let $b$ be a random binary vector of length $h$ with **any joint law**, let $\Gamma$ be its covariance, and let $`Y=\sum_{j<h} b_j x^j`$. Then its Shannon entropy in nats satisfies

~~~math
   \boxed{\displaystyle
        \mathsf H(Y)\le S_{n+h}-S+
             \tfrac12\ln\det(I_h+\Gamma^{1/2}K\Gamma^{1/2})
                 +O(\epsilon).}                                       \tag{9}
~~~

This allows the distribution to choose an arbitrary word for each distinct sum. It has a useful consequence for the full support. For a nonempty mask $I$ of $m$ sites and $1\le a\le m$, use $A(I,a)$ for sums on arbitrary subsets of **at most** $a$ of these sites. Write $`r=r_I`$. Then

~~~math
 \boxed{\begin{aligned}
   \ln |A(I,a)|&\le S_{n+h}-S+\tfrac12\ln\det(I_m+(a/k)K_I)
                                  +O(\epsilon)
               \\ &\le S_{n+h}-S+\tfrac r2\ln(1+am/r)+O(\epsilon).
 \end{aligned}}                                                       \tag{10}
~~~

Both statements hold simultaneously for every choice of mask. In particular, for a fixed mask in $[0,n)$ with $a=m$ and $`\ln|A(I,m)|\ge S-u`$, this implies

~~~math
                        Z\le u+\frac r2\ln(1+m^2/r)+O(\epsilon).      \tag{11}
~~~

It also applies to a different support of size $a$ per word by using $I=[0,n)$. In that case $m^2$ in (11) becomes $an$. One may retain the Gram determinant in the first line of (10) instead of the trace and rank upper bound. A uniform upper bound below $Z-u$ by a fixed proportion of $Z$ for even one such choice at each small-rate minimum would exclude failure of exponential growth.

### Comparing the two sets of weights

For any fixed coordinates $`v_i`$ of a recurrence evaluation matrix the Lewis weights satisfy

~~~math
       c_i^2=v_i^{\mathsf T}
              \left(\sum_a v_a v_a^{\mathsf T}/c_a\right)^{-1}v_i .
~~~

This identity is independent of the choice of basis. For each short window starting at $j$, $0\le j\le h$, write $`R=\max_{i<w}\widetilde c_{i+j}/c_i`$. The full matrix in parentheses with the long weights dominates the short one divided by $R$, by keeping the window alone and using the same recurrence basis. Restricting a basis to the window gives a basis since sequences extend uniquely in both directions. Thus $`\widetilde c_{i+j}^2\le R c_i^2`$ and $R\le1$. Applying the identity $`\sum_i U_i U_i^{\mathsf T}/c_i=I_k`$ gives

~~~math
     \|B_j z\|^2=\sum_{i\lt w}
             \frac{|\langle\widetilde U_{i+j},z\rangle|^2}{c_i},
      \qquad K_{jj}=\sum_{i\lt w}\widetilde c_{i+j}^2/c_i\le k .
~~~

A linear combination of the $`B_j`$ vanishes just when that combination of shifts vanishes on every recurrence sequence. Equivalently the corresponding polynomial is divisible by $G$. Indeed the recurrence gives one implication, and testing the first coordinate with arbitrary initial values after taking the polynomial remainder gives the other. Thus the real dimension of their span is the rational dimension stated above, which proves the rank assertion.

### Many simultaneous lifts

Let $\mathcal L$ be the lattice of real vectors $z$ such that $`(\widetilde U^{\mathsf T}z)_j\equiv\xi x^j/p`$ modulo one on $`0\le j<w+h`$, for some $\xi$. It is a subgroup of $p^{-1}(\widetilde U\mathbb Z^{w+h})^\vee$ and contains $(\widetilde U\mathbb Z^{w+h})^\vee$. Each element of $D[h]$ has a representative here with $`\|\widetilde U^{\mathsf T}z\|_1\le3k`$. Indeed its centered phases obey $G$ throughout, and at most three windows cover the positions since $n\le2w$. The long one-norm body is covered by $\exp(O(k))$ balls of radius $\sqrt k$ by the same volume estimate used above for $D$. Thus

~~~math
          \Theta=\sum_{z\in\mathcal L}e^{-\pi\|z\|^2}
                         \ge |D[h]|\exp(-O(k)).
~~~

For instance, take one covering ball containing the most representatives and subtract any single one from the rest, retaining the zero difference as well.

Draw $z$ with probability proportional to the summand of $\Theta$. Then $`\mathbb E zz^{\mathsf T}\preceq C I_k`$ for an absolute $C$. In fact for each $v$, completing the square and applying the centered lattice Gaussian bound to the exponential moment gives

~~~math
        \Pr(|\langle v,z\rangle|\ge t)
                      \le 2\exp(-\pi t^2/\|v\|^2)\qquad(v\ne0).
~~~

Write $V(z)$ for the matrix with columns $`B_j z`$ and $R(z)=V(z)^{\mathsf T}V(z)$. Then $\mathbb E R(z)\preceq C K$, by testing any linear combination of the columns. Also $\ker K\subseteq\ker R(z)$ for every $z$. Thus with $K^\dagger$ the inverse on the image and zero on the kernel,

~~~math
         \mathbb E\mathop{\mathrm{tr}}(K^\dagger R(z))
                  \le C\mathop{\mathrm{rank}}K\le Ck .
~~~

Keep the event where this trace is at most $2Ck$.

As in the [rounding argument for the dual set](one-dual-set-for-all-linear-readings-of-a-binary-word.md#a-gaussian-and-a-set-with-a-phase-bound), record the nearest integers to the coordinates of $z$ and of $4\widetilde U^{\mathsf T}z$. The record has entropy $O(k)$ by the displayed tail estimate and $`\sum_i\widetilde c_i=k`$. Indeed for a vector of norm at most four the rounded projection has entropy $`O(\|v\|)`$ by summing the Gaussian tail on nonzero bins. The conditional entropy on the retained event is also $O(k)$ since its probability is at least half. One record therefore captures probability $\exp(-O(k))$ on that event, hence at least $`|D[h]|\exp(-O(k))`$ points.

Subtract one fixed vector of the record on that event. Each difference $z'$ satisfies

~~~math
      \|z'\|\le\sqrt k,\qquad
      \|\widetilde U^{\mathsf T}z'\|_\infty\le1/4,\qquad
              \mathop{\mathrm{tr}}(K^\dagger R(z'))=O(k)
~~~

by the triangle inequality for the seminorm given by the square root of the trace. The phase vector has one-norm at most $k$ by the Lewis identity. Hence its frequency belongs to $D[h]$. Distinct differences yield distinct frequencies since congruence on $[-1/4,1/4]$ gives equality.

By (5) with $R=1,l=h$ we can select one such difference with frequency $\xi$ satisfying

~~~math
         \ln F_{1,h}(\xi)\le S_{n+h}-S+O(\epsilon).
~~~

Fix it and write $V=V(z')$, $`R_*=V^{\mathsf T}V`$. For every binary vector $b$ the lift $Vb$ lies in $`\mathcal P_{\xi Y}`$.

### Entropy and the Gram determinant

Let $N$ be independent and uniform on the Euclidean ball of radius $\sqrt k$. Given $Vb+N$, the number of possible values of $Y$ is at most $`F_{1,h}(\xi)`$. Consequently

~~~math
 \begin{aligned}
       \mathsf H(Y)&\le\ln F_{1,h}(\xi)+\mathsf I(b;Vb+N)
         \\ &\le S_{n+h}-S+\tfrac12\ln\det(I_k+V\Gamma V^{\mathsf T})
                    +O(\epsilon).
 \end{aligned}
~~~

The second inequality uses the Gaussian upper bound for differential entropy at fixed covariance. The noise covariance is at most the identity and the ball has log volume $O(k)$, for example by comparison with a cube inside and a Gaussian integral outside.

By the determinant identity for rectangular products, use $`\Gamma^{1/2}R_*\Gamma^{1/2}`$ inside the log determinant instead. The concave tangent inequality for log determinant gives

~~~math
  \ln\det(I_h+\Gamma^{1/2}R_*\Gamma^{1/2})
      \le \ln\det(I_h+\Gamma^{1/2}K\Gamma^{1/2})
                       +\mathop{\mathrm{tr}}(K^\dagger R_*).
~~~

Indeed, after dropping a negative term in the tangent, the coefficient of $`R_*`$ is $`\Gamma^{1/2}(I_h+\Gamma^{1/2}K\Gamma^{1/2})^{-1}\Gamma^{1/2}`$. Sandwiching it between two $K^{1/2}$ gives an operator bounded by the identity, and $`R_*`$ is supported on the image of $K$. This proves (9).

For (10), choose $Y$ uniform on $A(I,a)$ with one binary representative for each value. The covariance on the active sites has trace at most $a$. Swap the determinant to use $`K_I^{1/2}\Gamma_I K_I^{1/2}`$, where $`\Gamma_I`$ is this covariance. Taking the tangent at $`\Gamma_I=(a/k)I_m`$ costs at most $`(k/a)\mathop{\mathrm{tr}}(\Gamma_I)\le k`$ beyond that value, by the same argument. Finally $`\mathop{\mathrm{tr}}K_I\le mk`$ and the arithmetic-geometric mean inequality on the $r$ nonzero eigenvalues prove the second line. Neither (9) nor (10) yet gives the strict saving needed in (11).
