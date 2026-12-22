# The cost of a full signing after arbitrary parity tests

At an odd prime $p$ take any nonzero $x$, any width $n$ and $`F=\{0,\ldots,n-1\}`$. Use the columns $`v_i=(x^i,1)`$ in $`\mathbb F_p\times\mathbb Z`$. Let $A$ be minus the log probability that two independent fair binary words have the same sum of columns. For uniform independent bits $`B_i`$ write $`\sigma_i=(-1)^{B_i}`$. Put

~~~math
         T(p,x)=\#\left\{\sigma\in\{-1,1\}^F:
                             \sum_{i\in F}\sigma_i v_i=0\right\}.
~~~

Thus this is the [number of balanced complementary pairs](balanced-signings-with-no-holes-and-with-prescribed-separated-holes.md#a-finite-test-using-the-constant-term-alone), counting both orders.

## A bound in every affine subspace

Delete any $h$ positions and let $K$ be the remaining set. Prescribe $q$ independent binary parity equations on the surviving bits, written $`MB_K=b`$ over $`\mathbb F_2`$. The matrix can have rows of any weights, overlapping arbitrarily. For $`2<L\le4`$ put

~~~math
          s=\frac{L-2}{8L},\qquad
          R=\max\left\{0,\ 1-\frac{2(h+Lq)}n,
                              \ \frac{n-h-Lq}{2n-1}\right\}.
~~~

Write $`\chi(v_i)=e^{\mathrm i\theta_i}`$ for a uniform Haar character and

~~~math
       f(s;J)=-\ln\mathbb E_\chi
           \exp\left(-s\sum_{i\in J}(1-\cos\theta_i)\right),
                 \qquad f(s)=f(s;F).
~~~

**Theorem.** At every target $y$,

~~~math
  \boxed{\displaystyle
    \Pr\left(\sum_{i\in K}\sigma_i v_i=y\ \middle|\ MB_K=b\right)
                \le \exp(-R f(s))\le \exp(-R sA/\ln 3).}              \tag{1}
~~~

The joint probability pays the additional factor $2^{-q}$. In particular for each $\epsilon>0$, if $`q\le(1/2-\epsilon)|K|`$ the conditional probability is at most $`\exp(-c_\epsilon |K| A/n)`$ for $`c_\epsilon>0`$. Take $L=2+\epsilon$ for $`0<\epsilon\le1/2`$. The fraction $1/2$ cannot be included for general multipliers. When $x=1$ and $n$ is even, requiring opposite signs on paired sites forces a balanced return with $n/2$ checks.

There is a sharper bound at the ordinary bit length $`n=\lceil\log_2 p\rceil`$ with $x$ of order at least $n$. Write $a$ for the corresponding negative log collision probability **without** the cardinality, $t=a/n$, and $d$ for the [early recurrence degree](../2026-12-21/the-collision-bound-with-a-single-logarithm.md#keeping-the-projected-relations). For small $t$, $d\ll a/\ln(1/t)$. Taking $L=4$ in (1) gives

~~~math
  \boxed{\displaystyle
       \Pr\left(\sum_{i\in K}\sigma_i v_i=y,\ MB_K=b\right)
       \le 2^{-q}\exp\left(-a+
           O\left(d+n e^{-c/\sqrt t}+(h+q)t\right)\right).}           \tag{2}
~~~

Thus even after deleting $o(n)$ arbitrary sites and asking $o(n)$ arbitrary parity questions, the conditional probability of hitting a prescribed target is at most $\exp(-(1-o(1))a)$ as $t\to0$. This holds on **every transcript** of an adaptive parity decision tree, since the bits conditional on a transcript are uniform on the affine space given by the answers. The deletion set may also be chosen after the transcript if the questions are asked on the original word. Indeed, fix the bits at deleted positions and use (1) on the remaining affine space, whose codimension is at most the number of questions. The target may depend on the transcript and on the deleted bits.

If $T(p,x)>0$, let $q$ be the codimension of the affine span over $`\mathbb F_2`$ of the returning words in bit coordinates. Applying (2) with $h=0$ gives

~~~math
       \boxed{\displaystyle
         \ln\frac{2^n}{T(p,x)}
              \ge a+q\ln 2-O\left(d+n e^{-c/\sqrt t}+qt\right).}      \tag{3}
~~~

The same bound holds for any nonempty subfamily with its own codimension and size. In particular, for a family of size $2^n\exp(-(1+o(1))a)$ the codimension must be $o(a)$ when $t\to0$. A positive lower bound on the left of (3) divided by $n$ for the unrestricted return family remains open at high orders.

## Deleting sites without paying their full number

We first show that for every $J\subseteq F$,

~~~math
       f(s;J)\ge f(s)\max\left\{1-\frac{2|F\setminus J|}{n},
                                              \frac{|J|}{2n-1}\right\}. \tag{4}
~~~

The function of the set is nonnegative, increasing, translation invariant and submodular. For the last property use the [two-character covariance argument](the-cost-of-filling-nearly-all-sites-with-a-balanced-return.md#a-cost-for-the-original-powers). Increasing any coupling decreases the tilted mean of each $`1-\cos\theta_i`$. Integrating the new coupling from zero to $s$ shows that the cost of adding a site decreases when more sites are already present. This works on any interval of integer indices, by invertibility of $x$.

Write $`\Delta_j`$ for the cost of increasing the length of a consecutive interval from $j-1$ to $j$. These costs are nonnegative and decreasing, by adding sites at opposite ends. Start at a uniform position in $F$ and list the sites by increasing distance to that position, breaking ties to the left. Every prefix is an interval. Let $`r_i`$ be the rank of $i$ in this ordering, starting at one. For every realization, adding just the sites of $J$ in this order costs at least $`\sum_{i\in J}\Delta_{r_i}`$ by submodularity.

If $`r_i\le j`$, the starting point was at distance at most $j-1$ from $i$. Consequently $`\Pr(r_i\le j)\le2j/n`$. Summing by parts with $`\Delta_{n+1}=0`$,

~~~math
       \mathbb E\Delta_{r_i}
          =\sum_{j=1}^n(\Delta_j-\Delta_{j+1})\Pr(r_i\le j)
          \le\frac2n\sum_{j=1}^n\Delta_j=\frac{2f(s)}n .
~~~

Subtract the expected costs at missing positions from the sum over all sites. This proves the first term of (4).

For the second, fix one order of $F$ and use the costs in this order as nonnegative weights. Their sum is $f(s)$ and the sum on any subset is bounded above by the cost of that subset. The $2n-1$ translates $J+j$ with $`|j|\le n-1`$ cover each position in $F$ exactly $`|J|`$ times. Each intersection with $F$ costs at most $f(s;J)$ by monotonicity and translation. This gives the other term of (4).

## Finding the sites on which the checks are spread out

For $U\subseteq K$ write $r(U)$ for the binary rank of the columns of $M$ on $U$. Choose $J\subseteq K$ maximizing $`|J|-Lr(J)`$. Comparing with $K$ gives

~~~math
          |K\setminus J|\le L(q-r(J))\le Lq .
~~~

For every $U\subseteq J$ the same comparison yields

~~~math
                  r(J)-r(U)\le |J\setminus U|/L .                     \tag{5}
~~~

Condition on all bits outside $J$ under the prescribed parity equations. The remaining bits are uniform on an affine space whose check space $`C\subseteq\mathbb F_2^J`$ is the row space of the restriction of $M$ to $J$. The projection of $C$ to $U$ has dimension $r(U)$.

We claim that for all nonnegative functions $`g_i`$ on a bit,

~~~math
    \sum_{\gamma\in C}\prod_{i\in J} g_i(\gamma_i)
                  \le \prod_{i\in J}\big(g_i(0)^L+g_i(1)^L\big)^{1/L}. \tag{6}
~~~

For any random $\gamma$ in $C$, write $`h_i`$ for the entropy of $`\gamma_i`$ using natural logarithms. Order the coordinate maps by increasing $`h_i`$ and greedily take a basis of the dual of $C$. These coordinates determine $\gamma$, so its entropy is at most the sum of their $`h_i`$. For $`U_u=\{i:h_i\le u\}`$ the number of chosen costs exceeding $u$ is $`r(J)-r(U_u)`$. Integrating (5) over $u\ge0$ therefore gives

~~~math
               \mathsf H(\gamma)\le L^{-1}\sum_{i\in J} h_i .
~~~

If the left side of (6) is positive, sample $\gamma$ proportionally to the summand. The log of this sum is $`\mathsf H(\gamma)+\sum_i\mathbb E\ln g_i(\gamma_i)`$. Bound the entropy as above, then use nonnegative relative entropy against the bit law proportional to $`g_i^L`$. This proves (6), including the case of vanishing factors.

## Fourier inversion on the affine space

For fixed outside bits the conditional density of the remaining bits relative to fair bits is a sum of the Walsh characters indexed by $C$, each with a sign given by the affine translate. In the transform of the signing sum a character $\gamma$ gives factors $`\cos\theta_i`$ for $`\gamma_i=0`$ and $`\mathrm i\sin\theta_i`$ for $`\gamma_i=1`$. Taking absolute values and applying (6) bounds the conditional probability of any target by

~~~math
          \mathbb E_\chi\prod_{i\in J}
                   (|\cos\theta_i|^L+|\sin\theta_i|^L)^{1/L}.
~~~

Interpolate the two-entry norm between exponents two and four by Hölder. The norm at two equals one, and the fourth power of the norm at four is $`1-\tfrac12\sin^2(2\theta_i)`$. Hence each factor is bounded by

~~~math
    \big(1-\tfrac12\sin^2(2\theta_i)\big)^{(2-4/L)/4}
                \le \exp\big(-s(1-\cos(4\theta_i))\big).
~~~

Multiplication by four preserves Haar measure on the character group. The product average is thus bounded by $\exp(-f(s;J))$. Using (4) and the size of $J$ proves the first bound in (1), uniformly in the outside bits.

## Comparing the cost to ordinary collisions

For $\beta=1-e^{-2s}$, convexity on $0\le V\le2$ gives $e^{-sV}\le1-\beta V/2$. Taking $`V=1-\cos\theta_i`$ and multiplying, we obtain

~~~math
              e^{-f(s)}\le
               \mathbb E_\chi\prod_{i\in F}
                      (1-\beta\sin^2(\theta_i/2)).
~~~

The right side is the probability of matching sums and cardinalities for a fair word and its noisy copy at bit correlation $e^{-2s}$. By the [Walsh coefficient estimate](the-cost-of-filling-nearly-all-sites-with-a-balanced-return.md#the-upper-bounds), this is at most $\exp(-sA/\ln 3)$. Indeed the agreement polynomial $K(u)$ has nonnegative coefficients, $K(1)=1$ and $K(1/3)\le e^{-A/2}$. Hölder gives $K(e^{-2s})\le K(1/3)^{2s/\ln3}$ since $2s\le\ln3$. This finishes (1).

Finally drop the cardinality requirement. The comparison is then with $`C_\beta`$ in the [biased collision estimate (3)](two-collision-bounds-for-the-central-coefficient.md#the-bounds), since the two differences of bits have the same law in those experiments. At $L=4$ the parameter $\beta=1-e^{-1/8}$ is an absolute constant. The estimate gives $f(s)\ge a-O(d+n e^{-c/\sqrt t})$. Substituting in (1), using $1-R\le2(h+4q)/n$ and multiplying by $2^{-q}$ proves (2).

## Simultaneous powers and derivatives

There is a sharper form on the integral model of the [simultaneous signing test](one-complementary-pair-for-simultaneous-powers-and-derivatives.md#pointwise-theorem-before-reduction). Let $P$ be any monic integer polynomial of positive degree with unit constant term and $W=\ln M(P)>0$. Take the columns $`v_i=X^i\bmod P`$ in the power basis, using any width $n$, and the same prescribed $q$ checks after $h$ deletions. Put $`m=(n-h-4q)_+`$. Then for every target $y$,

~~~math
    \boxed{\displaystyle
    \Pr\left(\sum_{i\in K}\sigma_i v_i=y,\ MB_K=b\right)
                \le 2^{-q}\exp\big(-m\Phi_{1/2}(W)\big),}              \tag{7}
~~~

with the [truncated Gaussian function](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list). In particular $`\Phi_{1/2}(W)\ge0.99W`$ for $`0<W\le1/1000`$. Thus for the full simultaneous signing test in the integral model each independent parity constraint adds $\ln 2-3.96W$ to the lower bound $0.99nW$ on the negative log probability. This also applies to prime reductions whenever all the tested signings lift.

Indeed the proof of (5) and (6) and the Fourier estimate work on the torus without change. At $L=4$ they leave at least $m$ sites in $J$ and bound the conditional probability by $\exp(-f(1/16;J))$. Since $`1-\cos(2\pi u)\ge8\|u\|_{\mathbb R/\mathbb Z}^2`$, this is at most the truncated Gaussian integral on those sites at parameter $1/2$. Order $J$ by increasing exponent. The half log Gram determinant increase at each column is at least $W$, counting a rank increase as infinity. For the full prefix this follows by the [complementary volume and monic shift bound](one-complementary-pair-for-simultaneous-powers-and-derivatives.md#pointwise-theorem-before-reduction). Removing any predecessor can only increase the charge. In the variational formula, the minimum of the sum of squared predecessor forms subject to the new form being one decreases, and the charge is half the log of one plus the reciprocal minimum. The truncated Gaussian comparison therefore gives (7).

For the numerical bound set $z=(1/2)/(e^{2W}-1)$. The [truncation formula (3)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#how-much-the-truncation-costs) gives

~~~math
      0\le W-\Phi_{1/2}(W)
         \le \frac{e^{-z/4}}{4\sqrt{\pi z}\,\mathop{\rm erf}(\sqrt z/2)}
         \le e^{-1/(20W)}<0.01W ,
~~~

since $z\ge1/(5W)$ in the indicated range.

## Several signings and their random submasks

The equations may also couple any number $l$ of independent signings. In row $j$ let $`K_j`$ be its support and put $`h=\sum_j(n-|K_j|)`$. Prescribe any $q$ independent binary parity equations on the joint list of surviving bits. These can, for example, test the masks of disagreement between pairs of rows. At any prescribed targets $`y_j`$, the joint probability of the parity answers and all $l$ signing outcomes satisfies

~~~math
          \Pr(\text{all answers and outcomes})
                \le 2^{-q}\exp\left(
                    -\left(l-\frac{2(h+4q)}n\right)_+ f(1/16)\right). \tag{8}
~~~

Indeed choose $J$ on the joint list by (5) with $L=4$. Use the product of the $l$ character groups in Fourier inversion. The resulting product of norm bounds, after integration, is at most $`\exp(-\sum_j f(1/16;J_j))`$, where $`J_j`$ is the part of $J$ in row $j$. The total number missing is at most $h+4q$, so (4) proves (8). The same estimate holds after averaging over any random supports independent of the signs, even if the tests are chosen upon seeing the supports, provided there are at most $h$ deletions in total and the rank is $q$.
