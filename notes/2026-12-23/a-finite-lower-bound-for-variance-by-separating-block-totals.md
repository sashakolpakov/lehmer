# A finite lower bound for variance by separating block totals

## A test on a shorter word

Let $\alpha$ be a nontorsion algebraic unit. For a word of independent fair bits put

~~~math
     Y_n=\sum_{i=0}^{n-1}\epsilon_i\alpha^i,\quad
     \mu_n=\mathrm{law}(Y_n),\quad A_n=\mathrm{supp}\,\mu_n,
     \quad S_n=\ln |A_n|,\quad H_n=\mathrm H(\mu_n),\quad
     V_n=\mathrm{Var}(-\ln\mu_n(Y_n)).
~~~

Write $`H=\ln M(\alpha)>0`$ for its log Mahler measure, $d$ for its degree and $`d_0`$ for the number of conjugates of modulus one. Products over embeddings count both members of each complex pair. Define

~~~math
 B_\sigma=\frac1{\big||\sigma\alpha|-1\big|}
                   \quad(|\sigma\alpha|\ne1),\qquad
 C_*=\prod_{|\sigma\alpha|\ne1}(1+2B_\sigma),\qquad
 W_{L,n}= C_*^2\big((1+n)(1+2L)\big)^{d_0}.
~~~

**Theorem.** For every $1\le L\le n$,

~~~math
    \boxed{\displaystyle
        V_n\ge \left\lfloor\frac nL\right\rfloor
           \frac{|A_L|}{2^L}
           \left(S_L-H_L-\ln W_{L,n}\right)_+^2 .}                   \tag{1}
~~~

There is a stronger test (5) using all the multiplicities at length $L$. It applies to arbitrary finite abelian group readings as well. For the integer word, (1) applies unchanged to any reduction preserving the binary partition through length $n$.

When $`d_0=0`$ the cost $`\ln W_{L,n}=2\ln C_*`$ is independent of both lengths. Consequently, with $`v=\lim_n V_n/n`$ as in the [native variance estimate (8)](../2026-12-18/a-square-root-window-for-the-first-bit-at-reducing-primes.md#a-central-limit-theorem-for-the-native-word),

~~~math
    v\ \ge\ \sup_{L\ge1}
           \frac{|A_L|}{L2^L}\left(S_L-H_L-2\ln C_*\right)_+^2 .      \tag{2}
~~~

We give an explicit finite choice of $L$ proving $`v>0`$ for every such unit with $H\le1/50$. The bound depends on the particular unit. In the presence of unit-circle roots (1) still gives a finite test, with an additional logarithmic cost in $n$. Neither conclusion supplies the uniform lower bound in the [multiplicity problem](comparing-the-multiplicities-of-two-uniformly-chosen-subsets.md#one-open-counting-inequality).

## Orthogonal tests for independent summands

Let $Y$ be a sum of independent finite random variables in any abelian group. Take disjoint blocks of the variables, with block totals $`X_i`$. Write $\mu$ for the law of $Y$, $`\nu_i`$ for the law of $`X_i`$ and $`\rho_i`$ for the law of $`Y-X_i`$. For $x$ in the support of $`\nu_i`$ put

~~~math
             d_i(x)=D_{\rm KL}(\rho_i(\cdot-x)\Vert\mu).
~~~

For $I=-\ln\mu(Y)$ one has

~~~math
     \mathbb E(I\mid X_i=x)=\mathrm H(\rho_i)+d_i(x),\qquad
     \mathrm{Var}(I)\ge\sum_i \mathrm{Var}\,d_i(X_i).                 \tag{3}
~~~

Indeed the first equality follows by expanding the divergence. The centered conditional expectations are pairwise orthogonal by independence, and each has inner product with $I-\mathbb E I$ equal to its squared norm. Subtracting them from $I-\mathbb E I$ proves (3).

For example, in a fair binary sum let a relation on $w\ge2$ sites have all coefficients $1$ or $-1$. On the event that the bits on those sites select either the positive or the negative part, they give the same block total $x$. The event has probability $`b=2^{1-w}`$. Its centered indicator gives the variance contribution

~~~math
          \frac{b}{1-b}
             \big(\mathrm H(\mu)-\mathrm H(\rho_i)-d_i(x)\big)^2 .
~~~

This follows by projecting on that one indicator, since the other sites are independent of the event. The contributions for disjoint copies add. A relation by itself leaves a possible cancellation inside the square.

We now bound that contrast using only possible alternative totals. For a given block choose a symmetric set $`E_i`$ containing zero such that, whenever two complete inputs give the same output, the difference of their totals on this block belongs to $`E_i`$. Define

~~~math
       q_i(x)=\nu_i(x+E_i),\qquad
       l_i(x)=-\ln q_i(x),\qquad u_i(x)=-\ln\nu_i(x).
~~~

Then

~~~math
                 l_i(x)\le d_i(x)\le u_i(x).                         \tag{4}
~~~

For the lower bound, the support of the conditional output law at $x$ has $\mu$-mass at most $`q_i(x)`$. Relative entropy against a law restricted to that support and renormalized is nonnegative. The upper bound follows from $`\mu\ge\nu_i(x)\rho_i(\cdot-x)`$ pointwise.

The mean of $`d_i(X_i)`$ is the mutual information $`I(X_i;Y)`$ and lies between $`\mathbb E l_i(X_i)`$ and $`\mathrm H(\nu_i)`$. Thus (3) gives the finite test

~~~math
  \boxed{\displaystyle
    \mathrm{Var}(I)\ge
      \sum_i\ \min_{\mathbb E l_i(X_i)\le c\le\mathrm H(\nu_i)}
       \sum_x\nu_i(x)
          \big((l_i(x)-c)_+^2+(c-u_i(x))_+^2\big).}                  \tag{5}
~~~

The minimization is one-dimensional and piecewise quadratic. If the mutual information is available one can simply take it for $c$. One can also use the exact set of alternatives for each $x$ in $`q_i(x)`$.

For a convenient coarser version, let $`a_i`$ be the support size of $`\nu_i`$ and $`p_i`$ its least positive mass. Then the contribution of block $i$ is at least

~~~math
               a_i p_i
         \big(\ln a_i-\mathrm H(\nu_i)-\ln|E_i|\big)_+^2 .           \tag{6}
~~~

Indeed drop the second square, put $`c=\mathrm H(\nu_i)`$ in the first, and use weight $`p_i`$ at each point. Apply Jensen under the uniform law on the support, first to the squared positive part and then to the negative logarithm. The average of $`q_i(x)`$ there is at most $`|E_i|/a_i`$ by summing in the other order.

## Bounding the possible alternatives

Use the order $O=\mathbb Z[\alpha]$. For $t\ge0$ let $\mathcal C(t)$ consist of elements of $O$ with embedding moduli at most $`B_\sigma`$ at every nonneutral embedding and at most $t$ at the neutral ones. For a block starting at $j$ of length $L$, one can use the following set of differences in the unshifted block coordinates.

~~~math
 \begin{aligned}
     E_{j,L,n}
       =(A_L-A_L)\cap
          \big(\mathcal C(\min(j,n-j))
               +\alpha^L\mathcal C(\min(j+L,n-j-L))\big).
 \end{aligned}                                                        \tag{7}
~~~

Indeed for two words with the same total, set $`c_i`$ equal to the difference on their first $i$ sites divided by $`\alpha^i`$. This is in $O$ since $\alpha$ is a unit. At an exterior embedding, use the geometric sum on the first $i$ sites after the division. At an interior one use the negative of the difference on the remaining sites, also divided by $`\alpha^i`$. These are bounded by $`B_\sigma`$. At a neutral embedding both bounds apply with the corresponding numbers of sites. The block difference is $`\alpha^L c_{j+L}-c_j`$, proving (7).

Any translated box with radii $`b_\sigma`$ in the real and complex coordinates, using disks at complex places, contains at most $`\prod_\sigma(1+2b_\sigma)`$ elements of $O$. The integer norm puts distinct elements at distance at least one in the maximum embedding norm, so place disjoint open balls of radius $1/2$ around them and compare volumes. There are at most $`C_*(1+n)^{d_0}`$ choices of $`c_{j+L}`$. Given it, the neutral coordinates of $`c_j`$ lie in disks of radius $L$ around those of $`\alpha^L c_{j+L}`$ since the block difference belongs to $`A_L-A_L`$. Therefore $`|E_{j,L,n}|\le W_{L,n}`$. The use of the block difference saves a second factor of order $`n^{d_0}`$.

Use $\lfloor n/L\rfloor$ disjoint consecutive blocks in (6). The shifts of the blocks preserve their probabilities and every positive probability is at least $`2^{-L}`$. This proves (1). For (5), one can use (7) directly with the law $`\mu_L`$.

## An explicit length when there are no neutral roots

Assume from now on $`d_0=0`$. Choose any nonzero algebraic integer $a$ of $\mathbb Q(\alpha)$, for example $a=1$. Put

~~~math
 \begin{gathered}
    B=\max(1,\max_\sigma B_\sigma),\quad R=\sum_\sigma|\sigma a|,\qquad
    \delta=\min\left(\frac1{16R},\frac1{4(B+1)^{d-1}}\right),
    \\ q=\max_\sigma\min(|\sigma\alpha|,|\sigma\alpha|^{-1})<1,\qquad
       \theta_i=\sum_{|\sigma\alpha|<1}(\sigma a)(\sigma\alpha)^i
                 \qquad(i\in\mathbb Z).
 \end{gathered}
~~~

Choose positive integers $K,M$ with $`Rq^K\le1/4`$ and $`\max(|\sigma\alpha|,|\sigma\alpha|^{-1})^M>2`$ at some embedding. Define

~~~math
   \begin{aligned}
      b&=\cos(2\pi R\delta)\exp\left(-\frac{2\pi^2 R^2q^{2K}}{1-q^2}\right)
                         \prod_{|i|\lt K}|\cos(\pi\theta_i)|,
      \\ D&=\tfrac12\big((1+b)\ln(1+b)+(1-b)\ln(1-b)\big),
      \\ C_0&=\ln\frac{2^{-r_2}\sqrt{|\mathrm{disc}(O)|}}
                          {2^{r_1}\pi^{r_2}\delta^d},
   \end{aligned}
~~~

where $`r_1,r_2`$ count real embeddings and complex pairs. Let $`r_L`$ be the largest size of a dissociated subset of the first $L$ powers of $\alpha$, meaning one with no nontrivial signed relation with coefficients in $`\{0,1,-1\}`$. We will prove

~~~math
                 H_L\le LH+C_0-D r_L
                        \qquad (L\ge1),\qquad D\ge b^2/2>0.          \tag{8}
~~~

If $H\le1/50$, the [endpoint gain (5)](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) gives $`S_L\ge LH+\ln2-H`$. Let $`0<u<1/2`$ solve

~~~math
                  -u\ln u-(1-u)\ln(1-u)=H.
~~~

Then $`r_L\ge\gamma L`$ with $`\gamma=\max(u,1/M)`$. Indeed, every $`M`$th power forms a dissociated set by geometric domination at the chosen embedding. Also, the [first representative argument preceding (3)](fourier-decay-from-a-dissociated-set-of-shifts.md#a-finite-estimate-for-translates-of-a-mask) gives

~~~math
             e^{LH}\le |A_L|\le \sum_{i=0}^{r_L}\binom Li.
~~~

The argument uses only additivity. If $`r_L<uL`$, weighting the binomial expansion at $`u/(1-u)`$ bounds the right side by strictly less than $`e^{LH}`$. Thus one possible choice in (2) is

~~~math
       L=\max\left(1,\left\lceil
            \frac{C_0+2\ln C_*+1}{D\gamma}\right\rceil\right).
~~~

For this finite length the positive part in (2) is at least one. In particular

~~~math
              \boxed{\displaystyle
                  v\ge \frac{\exp(LH)}{L2^L}>0.}                    \tag{9}
~~~

Without the restriction on $H$, the finite test (2) still applies if one can verify a positive surplus at some length. The [bilateral flip argument](positive-information-variance-from-a-bilateral-character.md#the-result) gives qualitative positivity at every such unit with a binary collision. For the entropy rate alone the [bilateral character theorem (4)](../2026-12-20/a-shannon-entropy-bound-for-bilateral-characters.md#the-bounds) gives a stronger asymptotic deficit as $H\to0$. The finite constants in (8) allow the explicit choice of $L$ here.

## Proof of the entropy deficit

Work in the product of the real and complex embedding spaces, with multiplication by $\alpha$ denoted by $T$. Let $`\pi_s,\pi_u`$ project onto the interior and exterior coordinates. Both occur since $\alpha$ is a nontorsion unit. Use the torus modulo the embedded lattice $O$ with Haar probability. The covolume of $O$ in these coordinates is $`2^{-r_2}\sqrt{|\mathrm{disc}(O)|}`$ by the embedding determinant.

For $`z\in A_L`$ take the point $`\pi_s z\bmod O`$. Around it add the box with radii $`\delta|\sigma\alpha|^L`$ at the interior embeddings and $\delta$ at the exterior ones. These boxes inject and are disjoint on the torus. Indeed any overlap gives $`\pi_s(z-z')-\lambda`$ in twice the box for some $\lambda\in O$. Thus the interior coordinates of $\lambda$ are bounded by $B+1$ and the exterior ones by $2\delta$. The integer norm forces $\lambda=0$, since $`2\delta(B+1)^{d-1}<1`$. Now $`\alpha^{-L}(z-z')`$ has interior coordinates bounded by $2\delta$ and exterior ones bounded by $B$. The same argument gives $z=z'$.

Take the law $\nu$ obtained by choosing $z$ with law $`\mu_L`$ and adding uniform noise in its box. Each box has normalized volume $`\exp(-LH-C_0)`$, using the product formula. Thus

~~~math
                 D_{\rm KL}(\nu\Vert\mathrm{Haar})=LH+C_0-H_L.        \tag{10}
~~~

Use the trace pairing, with twice the real part at complex places, and take the characters

~~~math
       \chi_j(y)=\exp(2\pi\mathrm i\,\mathrm{Tr}(aT^{-j}y)),
       \qquad 0\le j\lt L .
~~~

They are well-defined since $`\alpha^{-1}\in O`$ and the trace of an algebraic integer is integral. A signed product is trivial exactly when the same signed sum of the powers $`\alpha^{-j}`$ vanishes, by nondegeneracy of the trace pairing and $`a\ne0`$. Multiplying these powers by $`\alpha^{L-1}`$ just reverses the list of the first $L$ powers. Hence there are $`r_L`$ dissociated characters.

At the point before adding noise the squared modulus of the mean of the $`j`$th character is

~~~math
                       \prod_{i=0}^{L-1}\cos^2(\pi\theta_{i-j}).
~~~

The numbers $`\theta_i`$ are real algebraic integers, by conjugate symmetry and the unit property. In particular none is a half-odd-integer. For $`|i|\ge K`$ the distance of $`\theta_i`$ from an integer is at most $`R q^{|i|}`$, by using the interior sum for $`i>0`$ and subtracting the exterior sum from $`\mathrm{Tr}(a\alpha^i)`$ for $`i<0`$. The inequality $`\ln|\cos(\pi t)|\ge-\pi^2t^2`$ on $`|t|\le1/4`$ follows from $`\sin^2(\pi t)\le1/2`$ and $`\ln(1-x)\ge-2x`$ on $0\le x\le1/2$. Summing the two geometric tails gives the exponential factor in $b$ for the modulus of the mean.

The independent noise changes the phase by at most $`R\delta\le1/16`$ turns, since each box radius multiplied by $`|\sigma\alpha|^{-j}`$ is at most $\delta$. Its own character mean has real part at least $`\cos(2\pi R\delta)`$. Each character therefore has mean modulus at least $`b>0`$ under $\nu$.

Finally use a Riesz product over the dissociated characters. Rotate each one by a scalar of modulus one so its real part $`f_j`$ has mean at least $b$ under $\nu$. The positive function $`\prod_j(1+b f_j)`$ has Haar integral one by expansion and dissociation, since $`b<1`$. Relative entropy against Haar is at least the $\nu$-mean of its logarithm, by comparison with the probability having this density. For each factor, concavity on $[-1,1]$ gives

~~~math
            \ln(1+b t)\ge
               \tfrac{1+t}2\ln(1+b)+\tfrac{1-t}2\ln(1-b).
~~~

Putting $`t=f_j`$ and integrating gives at least $D$. Also $`D\ge b^2/2`$ by its second derivative $`1/(1-b^2)\ge1`$ and vanishing value and derivative at zero. Thus (10) gives (8).
