# One alphabet for many lengths at the minimizing prime

## Simultaneous lower bounds without fixing an algebraic source

Fix a prime $`p`$ of bit length $`t`$ and a multiplier $`x`$ of order at least $`t`$. Write

~~~math
 A_j=\left\{\sum_{i\lt j}b_i x^i:b_i\in\{0,1\}\right\},\qquad
 s=\frac{\ln|A_t|}{t},\qquad
 w=\lfloor t s^{1/100}\rfloor .
~~~

A minimizing pair means that $`\ln|A_t|`$ is least among **all** such pairs at this bit length. Suppose uniform exponential growth fails. Keep exactly the exceptional set $`\mathcal E`$ of the [dyadic band theorem (1)](linear-masks-throughout-almost-every-dyadic-band.md#statement-at-the-original-bit-length), in particular $`\sum_{j\in\mathcal E}1/j<\infty`$.

**Theorem.** For every sufficiently large $`j\notin\mathcal E`$, every $`2^j\le t<2^{j+1}`$ and every minimizing pair there is a set $`C\subseteq\mathbb F_p^\times`$ with

~~~math
                 \boxed{\ln|C|=(1+o(1))w s.}                         \tag{1}
~~~

For every integer $`t s^{1/200}\le N\le t`$ one can choose a center $`y_N`$ so that for **every independent choice** of $`c_i\in\{0\}\cup C\cup(-C)`$,

~~~math
 \boxed{\displaystyle
   \#\left\{b\in\{0,1\}^N:
            \sum_{i\lt N} b_i x^i=y_N+\sum_{i\lt N-w} c_i x^i\right\}
            \ge 2^N \exp\big(-(1+o(1))Ns\big).}                       \tag{2}
~~~

The same $`C`$ works at all these lengths. On a translated interval shift both lists of exponents by the starting position and multiply the center by the corresponding power. The errors are uniform in these quantifiers. The log alphabet size in (1) is optimal to first order even if one requires only one representation and only at $`N=t`$. The loss $`Ns`$ in (2) is optimal to first order even for a single nonzero letter. We prove the sharpness statements at the end.

There is just one output interval in (2). No condition on degree preservation at strides is needed. The assumption of failure is used only to obtain a varying algebraic lift with quantitative bounds. The proof does not exclude such an alphabet.

## A finite statement for varying polynomials

Use the notation of [finite entropy rounding](finite-entropy-rounding-from-the-gram-determinants-of-a-word.md#the-finite-estimate). Let $`P`$ be any monic integral polynomial of degree $`d`$ with constant term $`\pm1`$, put $`h=\ln M(P)>0`$, $`S=th`$, $`L=\ln(1/h)`$, and suppose

~~~math
          Y=d+E_P(t)\le S h^{1/20},\qquad h\to0.                      \tag{3}
~~~

Here $`E_P(t)=F_P(t+d)-th`$ with $`F_P`$ the log covolume of fitting shifts at the indicated coefficient width. There is a monic multiple $`Q=P A`$ with unit constant term and

~~~math
        D:=\deg Q\ll S h^{4/100},\qquad
        H_A:=\ln M(A)\ll h^{1+3/100},\qquad
        E_Q(t)\ll S h^{3/100}.                                        \tag{4}
~~~

For **every** $`t h^{1/200}/2\le N\le t`$ and every $`z\in O_Q=\mathbb Z[X]/(Q)`$ with a real presentation

~~~math
           2z=\sum_{i\lt N}(1+v_i)X^i,\qquad
            \|v\|_\infty\le 1/1000,\quad
            \|v\|_2^2\le S h^{1/100},
~~~

we have

~~~math
       \boxed{\ln r_N(z;Q)
          \ge N(\ln2-h)-O\big(S h^{1/100} L^3\big).}                 \tag{5}
~~~

The error is $`o(Nh)`$ uniformly. In particular there is no implicit condition that $`t`$ has passed a further threshold depending on individual roots. The central target condition is imposed in $`O_Q`$, which can contain more coordinates than $`O_P`$.

## A simultaneous covering estimate

Here is the ingredient for moving from one multiple to another. Fix any absolute $`\eta>0`$. Let $`E`$ be a Euclidean subspace of $`\mathbb R^l`$ of dimension $`a`$, with $`\max_i\|\mathrm{proj}_E e_i\|^2\le\theta`$. Suppose $`\Gamma`$ is a full lattice in $`E`$ and every rank-$`k`$ sublattice of its dual has determinant at least $`e^{-k}`$. If $`\theta`$ is sufficiently small depending only on $`\eta`$, every point of $`E`$ is at distance from some point of $`\Gamma`$ bounded simultaneously by

~~~math
               \eta\quad\text{in sup norm},\qquad
               C\sqrt a\quad\text{in Euclidean norm}.                \tag{6}
~~~

For $`a=0`$ there is nothing to prove. For $`a>0`$ take the standard Gaussian on $`E`$ and multiply by smooth cutoff factors in all ambient coordinates with arguments $`4\mathrm e\,x_i/\eta`$. Use the cutoff $`\eta_0`$ from [the Gaussian estimate (4)](high-entropy-rounding-by-a-stationary-walk.md#two-densities-with-small-translation-costs), equal to one on $`[-1,1]`$ and zero outside $`[-2,2]`$. The Gaussian variances of the arguments are at most $`16\mathrm e^2\theta/\eta^2`$, and the sum of squared derivatives of the arguments in any unit direction is $`16\mathrm e^2/\eta^2`$. By that estimate, after normalization to a density $`f`$ we have uniformly

~~~math
             \int |\partial_u\sqrt f|^2\le 1/4+o_{\theta\to0}(1)
                       \qquad(\|u\|=1,\ u\in E).
~~~

Moreover $`\int\|x\|^2 f(x)\,dx\le a`$, since the angular average of the extra weight is nonincreasing in the radius. Multiply the amplitude $`\sqrt f`$ by a Lipschitz cutoff equal to one up to radius $`20\sqrt a`$ and decreasing linearly to zero at $`40\sqrt a`$. This loses at most $`1/400`$ in squared norm by Markov's inequality, and adds at most $`1/20`$ in the $`L^2`$ norm bound for each directional derivative by the product rule. Thus after normalization the amplitude is nonnegative Lipschitz with derivative energy matrix at most the identity.

Apply [Letwin–Reis–Rothvoss, Theorem 4.1](https://hexagonmath.org/pdf/2612.01564v1#page=12) to the lattice $`\mathrm e^{-1}\Gamma`$ and the single body given by $`\|x\|_\infty\le\eta/(2\mathrm e)`$, $`\|x\|_2\le40\sqrt a`$ inside $`E`$. The scaled dual satisfies the required determinant bounds with threshold one. Twice this body covers modulo that scaled lattice, proving (6).

## Choosing the successive multiples

For $`0\le a\le51`$ put $`t_a=\lfloor t h^{a/50}\rfloor`$. Thus $`t_0=t`$ and $`t_{51}\sim S h^{2/100}`$. The last quantity tends to infinity since $`1\le Y\le S h^{1/20}`$. Put $`\lambda=h^{1/100}`$. Choose a sufficiently large absolute integer $`K`$. For each $`0\le a\le50`$ use the [optimizer at a finite width (8)](finite-entropy-rounding-from-the-gram-determinants-of-a-word.md#choosing-a-multiple-at-a-finite-width) with the same penalty $`\lambda`$ and starting width $`\lfloor t_{a+1}/K\rfloor`$. Its hypotheses hold by (3) since $`Y/\lambda\le S h^{4/100}=o(t_{51})`$.

This gives polynomials $`Q_a`$ divisible by $`P`$ and widths $`j_a\asymp t_{a+1}/K`$, $`j_a\le 2t_{a+1}/K`$. As the widths decrease, $`Q_a`$ divides $`Q_{a+1}`$. Write $`D_a=\deg Q_a`$. The bounds there give

~~~math
 \begin{gathered}
       D_a\ll S h^{4/100},\qquad
       F_{Q_a}(l)\le lh+O(S h^{3/100})
                       \quad(t_{a+1}\le l\le t_a),
       \\ F_{Q_a}(l+1)-F_{Q_a}(l)\le\lambda\quad(l\ge j_a).
 \end{gathered}                                                        \tag{7}
~~~

Indeed $`t_a/t_{a+1}\ll h^{-1/50}`$. For $`Q=Q_0`$ this gives (4) by the optimizer inequality and subadditivity of excess. For every $`l\ge j_a`$, the dual of $`T_{Q_a}(l)`$ has every rank-$`k`$ determinant at least $`e^{-\lambda k}`$. Start at $`j_a`$ by optimality and project each subsequent dual lattice onto the preceding real relation space. The image lies in the preceding dual and the kernel lies in a rank-one lattice of step at least $`e^{-\lambda}`$ by (7). Determinants are at least the product of the kernel and image determinants by orthogonal projection.

At $`l\ge 2j_a`$ every squared coordinate projection on the perpendicular complement of the real relations is at most $`1-e^{-2\lambda}`$. Indeed use the nearer end of a subinterval with the selected coordinate at its endpoint and at least $`j_a`$ other sites. The normalized new relation perpendicular to those on the other sites has endpoint at least $`e^{-\lambda}`$ by the increment bound. Shifting consecutive powers is unimodular, so either end may be used.

## Passing to the next quotient

At length $`l=t_{a+1}`$, $`a<50`$, suppose a target in $`O_{Q_a}`$ is given with a real bit preimage $`u`$. There is a target in $`O_{Q_{a+1}}`$ reducing to it with a real bit preimage $`u'`$ satisfying

~~~math
             \|u'-u\|_\infty\le\eta,\qquad
             \|u'-u\|_2\ll\sqrt{D_{a+1}}.                             \tag{8}
~~~

Use $`\eta=10^{-6}`$ throughout. Put $`V,V'`$ for the spans of $`T_{Q_a}(l),T_{Q_{a+1}}(l)`$ respectively, so $`V'\subseteq V`$. Project $`T_{Q_a}(l)`$ onto $`E=V\cap (V')^\perp`$. The lattice obtained is full in $`E`$ by rationality, and its dual is the intersection of $`E`$ with the dual of $`T_{Q_a}(l)`$ in $`V`$. Thus (6) applies by the two conclusions after (7), the coordinate estimate using $`Q_{a+1}`$. Take an integral preimage $`b`$ of the initial target. Apply (6) to the projection of $`b-u`$ onto $`E`$ and subtract the corresponding integral relation from $`b`$. The remaining difference is in $`V`$ with projection onto $`E`$ satisfying (8). Add just that projection to $`u`$ to obtain $`u'`$. It now agrees with the adjusted integral preimage modulo $`V'`$.

We will also use (6) to obtain an integral center in $`O_Q`$ at every length $`N`$ in (5). Project $`\mathbb Z^N`$ orthogonally onto the complement of the real relations for $`Q`$. Its dual is a sublattice of the integer lattice, hence all its subdeterminants are at least one. The coordinate bound holds as $`N\ge 2j_0`$. Applying (6) to the projection of the half vector gives an integral reading with real bit preimage within $`\eta`$ of that vector in sup norm and $`O(\sqrt D)`$ in Euclidean norm.

## Counting on one interval while leaving the next interval open

For stage $`a`$ let $`l=N`$ at stage zero and $`l=t_a`$ thereafter. Set $`m=t_{a+1}`$ and $`n=l-m`$. Work with $`Q_a`$. We use the rectangular construction of [finite entropy rounding (4)–(6)](finite-entropy-rounding-from-the-gram-determinants-of-a-word.md#orthogonalizing-the-extra-sites) on the last $`n`$ sites, reserving the first $`m`$. Put

~~~math
                 W=S h^{1/100}L^3.
~~~

For any initial real sign offsets $`v`$ with $`\|v\|_\infty\le1/100`$, the construction gives random exterior bits and new sign offsets on the reserved sites, preserving the remainder of the whole real bit vector. If $`\Delta`$ denotes the change on those reserved **sign** offsets and $`\mathsf H`$ entropy, we have

~~~math
 \begin{aligned}
    &\|\Delta\|_\infty\le2\eta,\qquad
                       \mathbb E\|\Delta\|_2^2\ll W,
    \\ &\mathsf H(\text{exterior bits})\ge
          n\ln2-\big(F_{Q_a}(l)-F_{Q_a}(m)\big)
                                  -O(W+\|v\|_2^2).
 \end{aligned}                                                         \tag{9}
~~~

We give details because the uniform upper bound on individual increments is much larger than $`h`$. Retain the notation $`J,R,M,B_0,T,C_d`$ of that construction, and use $`\mu_i`$ here for its squared column norms $`\lambda_i`$. By (4) there and (7) here,

~~~math
      0<\mu_i\ll\lambda,\qquad
      \sum_i\mu_i\ll F_{Q_a}(l)\ll S .
~~~

The truncated matrix $`M`$ has operator norm at most three. The sum of its squared row norms is at most $`\sum_i\mu_i`$ and their maximum is $`O(\lambda)`$ by lower triangular contraction of $`T`$. As in (5) there the reserved column squared norms $`b_i`$ sum to $`O(D_a)`$.

In the matrix Poisson estimate there use $`\ell=\lambda L`$. The individual diagonal bound for $`D_0`$ is $`O(\mu_i\ln(\mathrm e/\mu_i))`$. Retaining this bound in (6) there and charging the diagonal correction $`(I-C_d)e_i`$ by $`O(\mu_i^2/\ell)`$ gives

~~~math
   \max_i (D_*)_{ii}\ll\ell,\qquad
   R_i^\top D_*^{-1} R_i\ll
                   \mu_i\ln(\mathrm e/\mu_i)+b_i/\ell .
~~~

Indeed $`\mu_i^2/\ell\ll\mu_i`$. Use the two cutoff densities as there, with the fixed support parameter $`\eta`$ instead of $`1/1000`$, Gaussian threshold $`\sqrt{20L}`$, and the regularizing term $`h^2 I`$ in the second precision. The squared derivative costs in the two tested directions at site $`i`$ are then bounded by a constant times

~~~math
     \epsilon_i^2=h^2+L\ell\,\mu_i\ln(\mathrm e/\mu_i)+L b_i .
~~~

The maximum tends to zero. Moreover $`\sum_i\mu_i\ln(\mathrm e/\mu_i)\ll S L`$ by concavity, padding to $`t`$ entries and using $`S/t=h`$. Thus $`\sum_i\epsilon_i^2\ll W`$.

The [coupling and predictable mixed-term cancellation](finite-entropy-rounding-from-the-gram-determinants-of-a-word.md#the-walk-and-its-entropy) apply with these individual costs. In detail the change of the full sign vector is the relation $`B_0 u`$, with $`u=e+w'`$ where $`e`$ consists of centered sign differences of conditional variance at most one and $`w'`$ is predictable with $`\mathbb E\|w'\|_2^2\ll W`$. The reserved change is $`-R_{\rm res}u`$ with sup norm at most $`2\eta`$. Its mean square is at most

~~~math
    2\sum_i b_i+2\|R_{\rm res}\|^2\mathbb E\|w'\|_2^2\ll W
~~~

by orthogonality and $`\|R_{\rm res}\|\le e^\lambda`$. This rank estimate is needed since the reserved interval can be much longer than $`S`$.

For the sign entropy the sum of the mean squared conditional sign biases is at most $`\sum_i\mu_i+O(W+\|v\|_2^2)`$ by the same predictable cancellation. The sum of the mean fourth powers is $`O(W+\|v\|_2^2)`$ because the sum of fourth powers of the row norms is $`O(\lambda S)`$ and the sign offsets are bounded. Taylor expansion in the Gram increments gives

~~~math
       \tfrac12\sum_i\mu_i
          \le F_{Q_a}(l)-F_{Q_a}(m)+O(\lambda S).
~~~

The chain rule and the scalar entropy bound from [the stationary walk](high-entropy-rounding-by-a-stationary-walk.md#entropy-of-the-signs) now yield (9).

## Finishing the count

Start with any real presentation from (5). After stage $`a<50`$ the exterior bits have been fixed. The remaining target is integral in $`O_{Q_a}`$ by subtraction. Use (8) to pass to $`O_{Q_{a+1}}`$, adding a correction of sup norm at most $`2\eta`$ and squared norm $`O(D_{a+1})`$ in sign coordinates. Fix one permissible choice for each history. The corrections in (9) are also determined by the exterior signs since the triangular system for $`u`$ has unit diagonal. At every stage the sign offsets have absolute values at most $`1/1000+204\eta<1/100`$. The expected squared norm of the current offsets is $`O(W)`$ at every stage by (8), (9), the initial bound and the fixed number of stages. This estimate is in expectation over the preceding choices. No simultaneous tail event is needed.

At the end there are $`t_{51}`$ reserved sites. Their target is integral modulo $`Q_{50}`$. The [oblique cube bound (3)](../2026-12-23/an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#a-covering-estimate) applies at $`j_{50}`$ and $`t_{51}`$ since $`j_{50}/t_{51}\le2/K`$, $`\lambda\to0`$, and the dual and increment bounds hold. Take $`K`$ sufficiently large in advance. Thus a real bit preimage within $`1/200`$ of the half vector gives an actual binary preimage. Reduction along the chain of divisors produces the original target. Distinct exterior choices produce distinct full words.

Use (9) conditionally at each stage and add by the entropy chain rule. Jensen on each monic orthogonalized shift gives $`F_{Q_a}(m)\ge (m-D_a)h`$ since $`P`$ divides $`Q_a`$. Thus (7) implies

~~~math
  F_{Q_a}(l)-F_{Q_a}(m)\le (l-m)h+O(S h^{3/100}).
~~~

The lost $`t_{51}`$ sites cost $`O(S h^{2/100})\ll W`$. This proves (5).

## Finding short integer multipliers while keeping the small offsets

From now on suppose $`P`$ is irreducible, $`d\ln(2t)\le S h^{1/20}`$, and (3) holds. Take **any** integer $`w\sim t h^{1/100}`$. We show that a single collection of at least

~~~math
                \exp\big(wh-O(S h^{3/100})\big)                        \tag{10}
~~~

nonzero elements of $`O_Q`$ has pairwise distinct nonzero images in $`O_P`$ and admits real coefficient preimages of length $`w`$ with sup norm at most $`h/w`$. This permits all the independent choices in (2).

First the extra factor $`A=Q/P`$ satisfies

~~~math
                   F_A(w)\ll S h^{3/100}.                             \tag{11}
~~~

Here is the comparison, which does not require $`A`$ to be cyclotomic. Use the [variational excess estimates (2) and (3)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) at common shift count $`t`$, much larger than all three degrees by (4). In their notation let $`f_G`$ be the circle log modulus minus $`H_G`$ and $`L_G`$ the variational value. We have $`E_G(t)\le L_G\le E_G(t)+d_G/2`$. Testing $`f_A=f_Q-f_P`$ against the maximizing density $`\nu_A`$ gives

~~~math
  L_A\le-\int\nu_A f_A
       \le 2\sqrt{L_A}(\sqrt{L_Q}+\sqrt{L_P})+3(L_Q+L_P).
~~~

Hence $`E_A(t)\ll E_Q(t)+E_P(t)+D\ll S h^{3/100}`$. Add $`w H_A`$ using (4) and monotonicity to obtain (11). For $`A=1`$ this holds immediately.

At width $`w>D`$, project the lattice $`T_A(w)`$ orthogonally off the real span of $`T_Q(w)`$. The projection has rank $`d`$, and log determinant

~~~math
 F_A(w)-F_Q(w)\le -wh+O(S h^{3/100})
~~~

by (11), (4) and $`F_Q(w)\ge(w-D)h`$. The kernel is exactly $`T_Q(w)`$ since it is saturated. The projected lattice in its span therefore has at least $`\exp(wh-O(S h^{3/100}))`$ points of norm at most $`h/w`$. Indeed translate a ball of radius $`h/(2w)`$ to meet at least its volume divided by the determinant in lattice points and subtract one of them. The log volume loss is $`O(d\ln(2t))`$ since $`1/h\le t`$ and $`d\le t`$. Each such point is a real coefficient preimage modulo $`Q`$ of an integral multiple of $`A`$. Different points give different remainders modulo $`Q`$. They also give different remainders modulo $`P`$ because $`P`$ is irreducible and $`H_A<h`$ by (4), so $`P`$ and $`A`$ are coprime over the rationals. Omit the origin to obtain (10).

Take the integral centers constructed after (8). Their **sign** offsets have sup norm at most $`2\eta`$ and squared norm $`O(D)`$. For each $`N`$ in (5) add to a center an arbitrary sum of these letters with arbitrary signs, or zero, at the $`N-w`$ successive powers of $`X`$ starting at exponent zero. In real coefficients the bit offset changes at a given site by at most $`w(h/w)=h`$. The new sign offsets have squared norm $`O(D+Nh^2)=o(S h^{1/100})`$ and sup norm at most $`2\eta+2h`$. Thus (5) applies to every choice for all sufficiently small $`h`$. Projecting all the resulting readings to $`O_P`$ preserves the lower multiplicity bounds.

## Returning to the minimizing prime

The [retained band estimates (3)–(5)](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands) give, at every pair in the theorem, a nontorsion unit reducing to $`x`$ with minimal polynomial $`P`$ of degree $`d`$ and

~~~math
       h=\ln M(P)\sim s,\qquad
       d\ln(4t)\ll t s^{13/12}/\ln(1/s).
~~~

Here $`s\to0`$ uniformly in these bands under the failure assumption. By the [squarefree determinant bound (7)](finite-entropy-rounding-from-the-gram-determinants-of-a-word.md#choosing-a-multiple-at-a-finite-width), this implies (3) and $`d\ln(2t)\le S h^{1/20}`$. The prescribed $`w`$ is asymptotic to $`t h^{1/100}`$ and every prescribed $`N`$ meets the lower cutoff in (5). The center and every single-letter target have representatives by binary words of length $`t`$. Thus the lifted letters are differences of such readings. Two distinct letters and also a letter and zero stay distinct on reduction since a nonzero discrepancy has absolute norm at most $`(4t)^d e^{th}<p`$. This proves (2) and the lower bound in (1).

For the reverse bound on alphabet size take any such family with at least one representation at length $`t`$. Lift a letter $`c`$ by the change in a chosen output when it replaces zero at input site zero. All output differences agreeing modulo the prime agree over the unit, even if one of the two differences is first multiplied by the unit, by the same norm estimate with exponents through $`t`$. Thus the letter change at site $`i`$ is the lifted $`c`$ multiplied by the $`i`$th power of the unit, independently of the other choices. At site $`0`$ and at site $`t-w-1`$ the change is a difference of two ordinary readings of length $`t`$. In an embedding of modulus $`R`$ the two comparisons give

~~~math
                    |\sigma c|\le t\max(1,R)^{w}.
~~~

Here the exponent $`w`$ uses $`t-1-(t-w-1)=w`$. Distinct letters differ by an algebraic integer of nonzero absolute norm. Divide the embedding box into cells with side a sufficiently small absolute multiple of $`1`$ in real coordinates, ensuring that two points in a cell have difference of modulus below one in every embedding. This gives log size at most $`wh+O(d\ln(2t))`$, proving the matching upper bound.

Finally the ordinary readings at length $`N-w`$ match their partition at the unit by the same norm comparison. Their number is at least $`\exp((N-w)h)`$ by the [ordinary rate bound (8)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums). Restrict the input to zero and any one nonzero letter. These distinct targets have disjoint representation sets, so at least one has multiplicity at most $`2^N e^{-(N-w)h}`$. Since $`w/N=o(1)`$, this proves the asserted first-order optimality.
