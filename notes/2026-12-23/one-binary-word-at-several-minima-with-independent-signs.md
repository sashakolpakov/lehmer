# One binary word at several minima with independent signs

## Amplification of the two-block loss

For each of $b$ indices take a nontorsion algebraic unit $`\alpha_i`$ that minimizes the number of binary readings at some length $`n_i`$. The minimizing lengths can differ. Repetitions of a length or of a unit are allowed. Write

~~~math
 A_i=\sum_{0\le j\lt n_i}\{0,\alpha_i^j\},\quad S_i=\ln|A_i|,\quad
 s_i=S_i/n_i,\quad Z_i=2S_i-\ln |A_i+\alpha_i^{n_i}A_i|.
~~~

Use **one** binary word $v$ of length $`\max_i n_i`$. Choose independent uniform signs $`\sigma_{ij}`$ and form the set of its possible joint readings

~~~math
 G=\left\{\left(\sum_{0\le j\lt n_i}\sigma_{ij}v_j\alpha_i^j\right)_{i=1}^b\right\}.
~~~

For $`D=\mathrm{diag}(\alpha_i^{n_i})`$, put $`Z(G)=2\ln|G|-\ln|G+DG|`$. Thus the second block repeats the sign pattern of the first. The common word in the second block may differ from the first word.

**Theorem.** Let $`s=\max_i s_i`$ be sufficiently small, $\ell=\ln(1/s)$ and $1\le b\le s^{-1/12}$. For absolute constants $c,C>0$,

~~~math
  0\le\sum_i S_i-\mathbb E\ln|G|
      \le C\sum_i\left(\frac{\ln(2b)}\ell Z_i
                         +n_i e^{-c s_i^{-3/4}}\right),                \tag{1}
~~~

~~~math
  \sum_i Z_i-2\left(\sum_i S_i-\mathbb E\ln|G|\right)
        \le\mathbb E Z(G)\le (1+C s^c)\sum_i Z_i .                  \tag{2}
~~~

The upper bound in (2) holds for every choice of signs. No arithmetic separation of the units is needed. One can use a winning prime input of $`n_i^3`$ bits and order at least $`n_i^3`$ at each coordinate, by [the exact lift through twice the length](a-supporting-line-at-every-ordinary-minimum.md#a-single-polynomial-and-its-quotient-volume). Signs change individual binary partitions by complements of bits and translations. This works also for the partition at twice the length. The prime in each coordinate may be chosen separately.

In particular for a sufficiently small absolute $\theta>0$, $b\le s^{-\theta}$ gives

~~~math
                 \mathbb E Z(G)\ge
                    \tfrac12\sum_i Z_i-C\sum_i n_i e^{-c s_i^{-3/4}}.   \tag{3}
~~~

For example, for $b$ copies of the same winner with $`Z_i\ge n_i e^{-s_i^{-2/3}}`$ and $s\to0$, the loss is at least $`b Z_i/3`$ in expectation. This concerns simultaneous readings with independent signs. The rate of a single ordinary reading is still governed by its own minimum.

## A bound for the character integral

Here work with a single unit $\alpha$, without a minimizing assumption. Write $P$ for its minimal polynomial, $n$ for the word length, and $`S=ns_0`$ for its log count with small $`s_0`$. Use the integer kernel $\Lambda$ of readings at $\alpha$ in $n$ positions and let $M$ be the greatest-rank minimizer over $M\subseteq\Lambda$ of

~~~math
                  \ln\det M+u(n-\mathrm{rank}\,M),\qquad u=\ln\sqrt2.
~~~

All determinants of lattices are covolumes in their spans. Put $`k=n-\mathrm{rank}\,M`$. For the primitive gcd $F$ of the rows, write $X=S-n\ln M(F)$ with $M(F)$ denoting Mahler measure, and $`\ell_0=\ln(1/s_0)`$. On the torus of characters of $\mathbb Z[\alpha]$ use Haar probability. Write $`t_j`$ for the character on $\alpha^j$ in turns and $`\|t\|`$ for distance to the nearest integer. For $`s_0^{1/12}/100\le a\le1`$ we claim

~~~math
 -\ln\int\exp\left(-a\sum_{j\lt n}\|t_j\|^2\right)
    \ge\ln\det M-O\left(\frac{X\ln(2/a)}{\ell_0}
                            +n e^{-c s_0^{-3/4}}\right),
               \qquad k\ll X/\ell_0.                                \tag{4}
~~~

Use the [early lattice construction](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#the-early-lattice-and-the-error-scale) at $`A=s_0^{-1/24}`$. Its parameters $Y,\lambda,w$ satisfy

~~~math
      1\ll Y\ll X\le S,\qquad \lambda=s_0^{5/6},\qquad
      w\asymp Y/s_0^{7/8}\ll n s_0^{1/8}.
~~~

It gives a monic unit polynomial $Q$ of degree $`d\ll X/\ell_0`$. Let $`T_j`$ denote its fitting shift lattice at width $j$. We have $`T_n\subseteq M`$, hence $k\le d$. At $w$ the dual of $`T_w`$ scaled by $e^\lambda$ has all sublattice determinants at least one, and $`\ln\det T_{w+1}-\ln\det T_w\le\lambda`$. The dual bound follows by comparison with primitive sublattices at the optimizing price $\lambda$.

Apply the [Gaussian integral calculation (7)](one-short-recurrence-comparing-the-largest-atom-with-the-full-count.md#a-gaussian-comparison-on-every-quotient) with $\rho=a/8$, early width $w$ and recurrence $Q$. The bound there is on this integral before any application to a probability. Its proof after the choice of recurrence requires only the dual and increment bounds just given, $`T_n\subseteq\Lambda`$, $\rho n/w\to\infty$ and $\rho/\lambda\to\infty$. In detail, if $\Gamma$ is the projection of $\Lambda$ off $`T_n`$, it bounds the integral by

~~~math
   \frac{(C/\sqrt\rho)^d}{\det T_n}
       \exp\left(O(w e^{-c\rho n/w}+n e^{-c\rho/\lambda})\right)
       \sum_{z\in\Gamma} e^{-c\|z\|_2^2/\rho}.
~~~

Here $`\rho n/w\gg s_0^{-1/24}`$ and $`\rho/\lambda\gg s_0^{-3/4}`$. The term $w e^{-c\rho n/w}$ is $`O(X/\ell_0)`$ since $`w\ll X/s_0^{7/8}`$. Choose a minimum-covolume sublattice $`J_0`$ of $\Gamma$, allowing zero. The [stable quotient argument after (7)](one-short-recurrence-comparing-the-largest-atom-with-the-full-count.md#recovering-the-count-and-the-entropy) bounds the Gaussian sum by $`C^d/\det J_0`$. Its full preimage in $\Lambda$ has covolume $`(\det T_n)(\det J_0)`$ by monic division and codimension at most $d$. Thus $`\ln\det M\le\ln\det T_n+\ln\det J_0+ud`$ by optimality. This proves (4).

## The random signs separate the character integrals

Apply the notation of (4) in each coordinate, writing $`M_i,k_i,X_i`$ for the corresponding objects. For a given array of signs let the bits of the common word be independent with arbitrary probabilities in $[1/4,3/4]$. Their probabilities may depend on the array. For the joint output $Z$ the largest atom is bounded, by Fourier inversion on the product of the character tori, by

~~~math
  I(\sigma)=\int\prod_j
       \exp\left(-\tfrac38\sin^2\left(\pi\sum_{i:j\lt n_i}\sigma_{ij}t_{ij}\right)\right).
~~~

Indeed the squared absolute characteristic function of a bit of probability $p$ at phase $t$ is $1-4p(1-p)\sin^2(\pi t)$. The bound is independent of the chosen probabilities.

At one position, averaging $\sin^2$ of the signed sum gives $`(1-\prod_i\cos(2\pi t_{ij}))/2`$, with only indices present there. This is at least

~~~math
          \frac1{2b}\sum_i(1-|\cos(2\pi t_{ij})|)
                      \ge\frac1b\sum_i\|2t_{ij}\|^2 .
~~~

Since $e^{-3z/8}\le1-(1-e^{-3/8})z$ on $[0,1]$, independence between positions bounds $\mathbb E I(\sigma)$ by the product of the integrals in (4) at $a=1/(4b)$. We used that doubling preserves Haar probability on each torus. This parameter satisfies (4) for each coordinate. By Jensen's inequality and the lower bound for entropy from the largest atom,

~~~math
 \mathsf H(Z\mid\sigma)\ge -\mathbb E\ln I(\sigma)
       \ge\sum_i\ln\det M_i-
        O\left(\sum_i\left(\frac{\ln(2b)}{\ell}X_i+
                               n_i e^{-c s_i^{-3/4}}\right)\right).   \tag{5}
~~~

This remains valid with additional conditioning on independent random centers used to choose the bit probabilities.

## Recovering the missing volume by choosing the bit probabilities

For each coordinate use orthogonal projection $`E_i`$ off the span of $`M_i`$ in $`k_i`$ orthonormal coordinates. Let

~~~math
    K_i=E_i[-1/2,1/2]^{n_i},\qquad J_i=E_i\Lambda_i,\qquad
    V_i=\mathop{\mathrm{vol}}(K_i\bmod J_i).
~~~

The lattice $`M_i`$ is saturated in the integers by optimality and torsion freeness of the reading. Thus $`J_i`$ is discrete, possibly of deficient rank. Use quotient volume induced by Lebesgue measure. By [the projected cube formula and its dilation inequality](one-volume-formula-for-all-images-of-an-ordinary-binary-word.md#a-single-projected-cube),

~~~math
 \begin{aligned}
           S_i&=\ln\det M_i+\ln V_i+O(s_i^{1/48}X_i),
 \\ \ln\mathop{\mathrm{vol}}\big((K_i/(2b))\bmod J_i\big)
                &\ge \ln V_i-k_i\ln(2b).
 \end{aligned}                                                        \tag{6}
~~~

Independently choose $`U_i`$ uniformly on $`(K_i/(2b))\bmod J_i`$, independently of the signs. Take measurable $`a_i\in[-1/2,1/2]^{n_i}`$ with $`E_i a_i/(2b)=U_i\bmod J_i`$. One can choose a lift in the scaled body by enumerating the period shifts of a fundamental domain, then minimize the Euclidean norm on the compact convex fiber inside the cube. The latter choice is piecewise affine by considering the finitely many faces. Conditional on $`U=(U_i)_i`$ and the signs, take independent bits with probabilities

~~~math
             p_j=\tfrac12+\frac1{2b}\sum_{i:j\lt n_i}\sigma_{ij}a_{ij}
                     \quad\in[1/4,3/4].
~~~

The output $Z$ together with the signs determines
$`E_i(\sigma_{ij}(v_j-1/2))_{j<n_i}`$ modulo $`J_i`$. The difference between this estimate and $`U_i`$ is represented by

~~~math
           W_i=E_i\big(\sigma_{ij}(v_j-1/2)-a_{ij}/(2b)\big)_{j\lt n_i}.
~~~

For fixed $U$, averaging the signs and bits gives independent centered coordinates before projection, each of variance at most $1/4$. Indeed the cross terms in $`\mathbb E[\sigma_{ij}(p_j-1/2)\mid U]`$ vanish. Therefore $`\mathbb E\|W_i\|_2^2\le k_i/4`$.

Write $\mathsf h$ for differential entropy and $`J=\prod_i J_i`$. Conditional on $\sigma,Z$, the error modulo $J$ is a translated reflection of $U$. Hence

~~~math
    \mathsf h(U\mid \sigma,Z)
        =\mathsf h(W\bmod J\mid \sigma,Z)
        \le\mathsf h(W)\le O\left(\sum_i k_i\right).
~~~

Here $`W=(W_i)_i`$. The chosen lifts $`E_i a_i/(2b)`$ of $`U_i`$ have bounded densities on bounded sets. Conditioning on a bit string and signs reweights these densities, and each error for fixed string and signs is an affine reflection. Reduction modulo $J$ can only decrease entropy, by separating off the discrete index of a period translate. The last inequality follows from the Gaussian entropy bound and the second moments. Thus (6) gives

~~~math
  \mathsf I(U;Z\mid\sigma)
     \ge\sum_i \ln V_i-O\left(\ln(2b)\sum_i k_i\right).
~~~

Add (5) with conditioning on $U$ to this inequality. Since $`\mathbb E\ln|G|\ge\mathsf H(Z\mid\sigma)`$, (4) and (6) bound the deficit in (1) with $`X_i`$ in place of $`Z_i`$. At each minimum the [native excess bound](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial) gives $`X_i\ll Z_i`$, as required.

## Comparing the losses

The coordinate projections of $G$ are translates of $`A_i`$. Bounding $`|G+DG|`$ by the product of its projected counts gives the lower bound of (2).

For the upper bound write $`L_i=\ln|A_i+A_i|-S_i`$. We have

~~~math
            L_i\le k_i\ln2+O(s_i^{1/48}X_i)\ll s_i^c Z_i
~~~

by the [alphabet comparison (2)](one-volume-formula-for-all-images-of-an-ordinary-binary-word.md#a-single-projected-cube) and the [ordinary rank estimate (4)](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial), which gives $`k_i\ln(1/s_i)\ll s_i^\rho X_i`$ for an absolute $\rho>0$.

Take a largest fiber $`F_i`$ of the map $`(x,y)\mapsto x+\alpha_i^{n_i}y`$ on $`A_i^2`$. Adding any member of $`F_i`$ to one chosen representative of each output defines an injection from the product of the output set and $`F_i`$ to $`(A_i+A_i)^2`$. Indeed applying the same linear map recovers the original output up to a fixed translation. Thus $`\ln|F_i|\le Z_i+2L_i`$. Every fiber on $G^2$ has size at most $`\prod_i |F_i|`$, proving (2). Now (3) follows by choosing $\theta$ small enough in (1).

## A growth bound from the joint losses

At $`N_j=2^j`$ let $`s_j`$ be the minimum log count per site over nontorsion algebraic units, using a fresh choice of winner for each $j$. The rates are nonincreasing by concatenating two blocks. Write $`S_j=N_js_j`$. Take $`b_j=\lfloor s_j^{-\theta}\rfloor`$ signed readings of the same winner on one word and put

~~~math
              \mathcal J_j=\frac{\mathbb E Z(G_j)}{S_j}.
~~~

For every $m\ge 2$ we obtain

~~~math
       \boxed{\displaystyle
       s_m^{-\theta}\ll 1+(\ln m)^{4\theta/3}
                             +\sum_{j=1}^m \mathcal J_j.}               \tag{7}
~~~

Indeed let $`Z_j`$ denote the ordinary two-block loss for that winner. At every sufficiently small $`s_j`$, the [shorter prefix bound (4)](a-supporting-line-at-every-ordinary-minimum.md#one-slope-for-all-lengths-and-alphabets) at $`N_j/2`$ implies
$`N_j(s_{j-1}-s_j)\ll Z_j`$. Put $`z_j=s_j^{-\theta}`$. Consequently

~~~math
       z_j-z_{j-1}\le\theta z_j\ln(s_{j-1}/s_j)
           \ll z_j Z_j/S_j
           \ll \mathcal J_j+\exp(-c' z_j^{3/(4\theta)})
~~~

by (3), absorbing the polynomial factor $`z_j/s_j`$ in the exponential. Start summing just after the last index $j\le m$ with $`z_j\le (C\ln m)^{4\theta/3}`$. Take $C$ large enough that the initial index qualifies, all subsequent rates are sufficiently small, and each subsequent exponential is at most $m^{-2}$. This proves (7).

In particular, a bound $`\sum_{j\le m}\mathcal J_j=O(\ln m)`$ would give $`s_m\gg (\ln m)^{-1/\theta}`$. Even a bounded sum would give $`s_m\gg (\ln m)^{-4/3}`$. Conversely, along any sequence with $`s_m(\ln m)^{4/3}\to0`$, the joint losses through $m$ must total at least a constant times $`s_m^{-\theta}`$. The exponential term in (3) still allows extremely small individual losses to accumulate, and no upper bound on the joint losses sufficient for a positive uniform rate is proved here.
