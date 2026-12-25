# A binary count at growing periods by averaging over prime rows

## The bound for a single binary word

Take a nontorsion algebraic unit $\alpha$ with $H=\ln M(\alpha)$ sufficiently small. Assume the gcd of the positive exponents in its minimal polynomial is one and no nontorsion unit of at most its degree has log measure at most $H/2$. These are the [hypotheses at the retained minima](equidistribution-of-predicted-positions-at-all-powers-of-bounded-measure.md#local-equidistribution-at-minimizing-inputs).

For nonempty finite $A\subset\mathbb Z$, independent fair bits $`X_i`$ and positive integer $q$, put

~~~math
     Y_A=\sum_{i\in A}X_i\alpha^i,\qquad
     z_q(A)=\frac12\sum_{a\bmod q}
      \left|\frac{\#\{i\in A:i\equiv a\bmod q\}}{|A|}-\frac1q\right|.
~~~

**Theorem.** Fix $R\ge1$. For $1\le q\le\exp(H^{-1/4})$ write $B=qH$, $L=\ln(2q/H)$. There is a constant $`c_R\gt0`$ such that uniformly in $A,q$,

~~~math
  \boxed{\displaystyle
   \frac{\ln|\mathrm{supp}\,Y_A|}{H|A|}
       \ \ge\ \frac{-\ln\max_y\Pr(Y_A=y)}{H|A|}
       \ \ge\ 1+
          \frac{c_R z_q(A)}{\sqrt{(1+BL)\ln(2+BL)}}-O_R(H^R) .}       \tag{1}
~~~

The estimate includes every fixed polynomial range in $1/H$. It gives [local equidistribution at the retained indices](#local-equidistribution-at-the-retained-indices) even for Boolean combinations of sets selected by the largest atom alone.

To retain the leading one, split the positions into rows at an auxiliary prime stride. Hölder's inequality then gives a large exponent in the Fourier integral on each row. The lattice comparison has exponentially small relative error at that exponent. We check that the powered unit has the required arithmetic properties after a further splitting.

## What the lattice estimate requires

For a unit $\gamma$, price $u=\ln\sqrt2$ and finite $V\subseteq\mathbb Z$, write

~~~math
 C_\gamma(V)=\min_M
           \big(\ln\det M+u(|V|-\mathrm{rank}\,M)\big)
~~~

over sublattices of the integer relations on $`(\gamma^i)_{i\in V}`$. Use Euclidean covolume in the span and $\det0=1$. The [periodic mask bound (1)](covering-periodic-masks-by-translates-of-their-relations.md#a-bound-beyond-the-inverse-of-the-log-measure) gives, for $g=\ln M(\gamma)$ sufficiently small and positive,

~~~math
   Qg\le\exp(cg^{-1/3}\ln(1/g))\quad\Longrightarrow\quad
   C_\gamma(V)\ge g|V|
          \left(1+\frac{c' z_Q(V)}{\sqrt{(1+Qg)\ln(2+Qg)}}\right)    \tag{2}
~~~

for nonempty $V$, with absolute $c,c'\gt0$. We will apply (2) using the following precise inputs to its proof in place of the original hypotheses on $\gamma$. For each divisor $j$ of $Q$, put $`f_j=[\mathbb Q(\gamma):\mathbb Q(\gamma^j)]`$. We need $`f_j\le j/2`$ when $j\gt1$ and

~~~math
  \dim_{\mathbb Q(\gamma^j)}
         \mathrm{span}\{\gamma^a:a\in J\}
     \ \ge\ \frac{f_j |J|}{j}\left(1+\frac{1-|J|/j}{2}\right)
                     \quad(J\subseteq\mathbb Z/j).
~~~

Indeed the degree bound enters the [progression argument](covering-periodic-masks-by-translates-of-their-relations.md#progressions-and-fourier-coefficients). The rank estimate gives both the [full formal rank bound (5)](covering-periodic-masks-by-translates-of-their-relations.md#the-formal-rank-of-an-optimizing-lattice) and the [basis law (4)](equidistribution-of-predicted-positions-at-all-powers-of-bounded-measure.md#the-rank-of-a-set-of-rows) used in the [finite estimate for bounded periods times log measure](equidistribution-of-predicted-positions-at-all-powers-of-bounded-measure.md#a-finite-inequality-for-integer-relations-at-any-stride). The remaining steps of (2) only require a nontorsion unit with small log measure.

## Choosing the auxiliary prime

Use $`\mu_m`$ for the complex $m$-th roots of unity. Choose a prime $`p\asymp_R L`$ with $p\nmid q\varphi(q)$, taking the lower constant sufficiently large in terms of $R$. This is possible by the prime number theorem since the product of the primes in $`[v,2v]`$ has log asymptotic to $v$, whereas $\ln(q\varphi(q))\le2\ln q$. Put $y=\alpha^p$. We have $\mathbb Q(y)=\mathbb Q(\alpha)$, since the degree loss divides $p$ by the [tiling argument](comparing-shift-laws-for-a-unit-and-its-powers.md#tiling-the-roots-over-each-conjugate), and full loss is excluded by exponent gcd one. Write $a$ for the exponent gcd of the minimal polynomial of $y$ and set

~~~math
            h=\gcd(a,q),\qquad \gamma=y^h,\qquad Q=q/h.
~~~

Thus $`[\mathbb Q(y):\mathbb Q(\gamma)]=h`$ since writing the minimal polynomial as $F(T^h)$ gives an irreducible $F$ for $\gamma$. Counting embeddings shows that the log measure of $\gamma$ is $pH$. Its minimal polynomial has exponent gcd $a/h$ coprime to $Q$.

For any divisor $d$ of $q$, let $K=\mathbb Q(\alpha)$ and $E=\mathbb Q(y^d)$. Denote $`[K:E]`$ by $e$. Apply the tiling argument to $\alpha$ at stride $pd$. In detail, $`K\subseteq E(\mu_{pd})`$. Otherwise the extension $`K(\mu_{pd})/E(\mu_{pd})`$ has degree $l\gt1$ and acts on $\alpha$ through multiplication by $`\mu_l`$, being the splitting field for $T^{pd}-\alpha^{pd}$. Hence $`[K:\mathbb Q(\alpha^l)]=l`$ by counting the images, contradicting exponent gcd one by substitution. Thus $K/E$ is abelian Galois.

For a root of unity $\eta\in K$, the condition $\alpha^v\eta\in E$ forces $e\mid v$. Indeed the norm of $\alpha$ to $E$ has this form with $v=e$. By Bézout we obtain such an element of $E$ with exponent $w=\gcd(e,v)$ and log measure at most $wH/e$ by counting embeddings. If $w\lt e$ this is at most $H/2$, contrary to hypothesis.

The group $G=\mathrm{Gal}(K/E)$ acts on $\alpha$ by ratios $`\xi_\sigma=\sigma(\alpha)/\alpha`$ generating $`\mu_m`$, with $m\mid pd$. Since $\alpha^m\in E$, we have $e\mid m$. If $\sigma$ acts by exponent $t$ on $`\mu_m`$, commutativity gives $`\tau(\xi_\sigma)/\xi_\sigma=\xi_\tau^{t-1}`$ for all $\tau\in G$. Thus $`\alpha^{t-1}/\xi_\sigma\in E`$ and $e\mid t-1$. So $G$ acts trivially on $`\mu_m/\mu_{m/e}`$. The cocycle identity $`\xi_{\sigma\tau}=\xi_\sigma\sigma(\xi_\tau)`$ gives a homomorphism $`\sigma\mapsto[\xi_\sigma]`$ onto this quotient, since the images generate it. Both groups have order $e$, so the ratios represent each coset exactly once.

The action of $G$ on $`\mu_m`$ is faithful. Indeed if $\sigma$ fixes $`\mu_m`$, then commuting $\sigma$ with every $\tau\in G$ shows that $`\tau(\xi_\sigma)=\xi_\sigma`$. Multiplication by $`\xi_\sigma`$ preserves the full set of ratios by the cocycle identity. As in [the proof of the rank bound (3)](equidistribution-of-predicted-positions-at-all-powers-of-bounded-measure.md#the-rank-of-a-set-of-rows), this would make the full set of conjugates of $\alpha$ invariant under the subgroup generated by $`\xi_\sigma`$, since embeddings preserve this subgroup. The exponent gcd condition forces $`\xi_\sigma=1`$. Thus $e\mid\varphi(m)$ and $p\nmid e$ since $p\nmid q\varphi(q)$. In particular $e\mid d$.

Raising the ratios to $p$ gives the ratios for $y$. They generate $`\mu_{m'}`$ with $m'=m/\gcd(m,p)$. Because $p\nmid e$, they still give one representative of every coset of $`\mu_{m'/e}`$ and the action on the quotient is trivial. At $d=h$ the extension has degree $h$, and the conjugates of $y$ over $E$ are precisely its multiples by $`\mu_h`$. Therefore $m'=h$ and the action on $`\mu_h`$ is trivial. By faithfulness on $`\mu_m`$ and $m\mid ph$ the group embeds into the automorphisms of $`\mu_p`$ (or is trivial). Hence

~~~math
                               h\le p-1 .                              \tag{3}
~~~

For any divisor $j$ of $Q$, take $d=hj$ above. Then $h\mid e$ and the degree of $\gamma$ over $\mathbb Q(\gamma^j)=E$ is $e/h$, dividing $j$. The extension is still abelian Galois. Raising the ratios for $y$ to power $h$ gives one representative per coset of $`\mu_{m'/e}`$ in $`\mu_{m'/h}`$, after removing repetitions. Indeed the map from the previous quotient onto this one has kernel of size $h$, and there are exactly $e/h$ different ratios by the degrees. The action on the quotient remains trivial. Thus the [rank proof](equidistribution-of-predicted-positions-at-all-powers-of-bounded-measure.md#the-rank-of-a-set-of-rows) works at $\gamma,j$, since the exponent gcd of $\gamma$ is coprime to $j$ and the only excluded symmetries there have order dividing $j$. For $j\gt1$ we have $e/h\le j/2$ since equality $e/h=j$ would force the exponent gcd of $\gamma$ to be divisible by $j$ by substitution.

This proves the arithmetic inputs of (2) at $\gamma,Q$. Also $pH\to0$, and the cutoff there holds since $`p\ll_R H^{-1/4}`$ and

~~~math
            \ln(2+QpH)\ll H^{-1/4}
                =o\left((pH)^{-1/3}\ln(1/(pH))\right).
~~~

## Combining the rows in Fourier inversion

For Haar probability on the character group of $`\mathbb Z[\alpha]`$, write $`\chi(\alpha^i)=\exp(2\pi\mathrm i x_i)`$ and

~~~math
       f(A)=-\ln\int\exp\left(-\frac14
                \sum_{i\in A}(1-\cos(2\pi x_i))\right)\,d\chi .
~~~

By Fourier inversion and $`|\cos(\pi x)|\le\exp(-(1-\cos(2\pi x))/4)`$ we have $`-\ln\max_w\Pr(Y_A=w)\ge f(A)`$. We prove the same lower bound as in (1) for $`f(A)/(H|A|)`$.

Use $`A_r=\{j:r+pj\in A\}`$ for $0\le r\lt p$. In the integral for $f$, apply Hölder with exponent $p$ to the products on the $p$ rows. Each row then uses the Haar character law on the powers of $y$ with parameter $p/4$. Indeed restricting the character to $`\alpha^r\mathbb Z[y]`$ gives Haar measure on its dual, as is seen by integrating the individual characters of this dual. The unit condition includes all negative powers. Thus the [large-parameter lattice estimate (4)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#large-parameters) gives

~~~math
       f(A)
                \ge \frac{1-O(\exp(-c_0p))}{p}\sum_r C_y(A_r)         \tag{4}
~~~

for an absolute $`c_0\gt0`$, using the same price $u\lt1$. The choice of the lower constant for $p$ makes the error $O(H^R)$.

Split each $`A_r`$ further as $s+hj$ for $0\le s\lt h$, with resulting sets $`A_{rs}`$ of $j$. The $h$ rows are independent over $\mathbb Q(\gamma)$, so their relation lattice is an orthogonal direct sum. Its cost is the sum of the separate costs. For the lower bound project any sublattice onto one factor and continue with the kernel. The product of the two covolumes is at most the original covolume by lifting a basis of the projected lattice, adjoining a basis of the kernel and projecting the lifts off the kernel span. For the upper bound take the direct sum of optimizers. Thus

~~~math
                    C_y(A_r)=\sum_s C_\gamma(A_{rs}).
~~~

Apply (2) to each nonempty term, with log measure $pH$ and $`QpH\le pB\ll_R BL`$. Under $j\mapsto r+ps+phj$ the residues modulo $Q$ map bijectively to one class modulo $h$ in $\mathbb Z/q$, since $p\nmid q$. By the triangle inequality

~~~math
         z_q(A)\le z_h(A)
                   +\sum_{r,s}\frac{|A_{rs}|}{|A|}z_Q(A_{rs}),
~~~

omitting empty sets. Indeed replacing each conditional law by uniform on that class leaves the masses modulo $h$ unchanged.

To recover the missing $`z_h(A)`$ term, use the [direct binary estimate (11)](equidistribution-of-predicted-positions-at-all-powers-of-bounded-measure.md#ordinary-binary-sums) with one change of constant. Indeed the integrand of $f$ is at most $`\exp(-2\sum_{i\in A}\|x_i\|_{\mathbb R/\mathbb Z}^2)`$. Put $`e_h=[\mathbb Q(\alpha):\mathbb Q(\alpha^h)]`$, $`b_h=hH/e_h`$, $`c_*=4h/(3e_h)`$. By the [basis law (4)](equidistribution-of-predicted-positions-at-all-powers-of-bounded-measure.md#the-rank-of-a-set-of-rows) for the sign of the occupancy deviations, a random basis of rows modulo $h$ covers $`(e_h/h)|A|(1+z_h(A)/2)`$ positions on average. Each position has coverage probability at most $`3e_h/(2h)`$, so twice the total squared distance dominates $`c_*`$ times the expected sum on the covered positions. By convexity of the log integral of the exponential, independence on each fixed basis and the [Gaussian bound](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list) applied in decreasing order on each selected row as in the proof of the direct binary estimate, we obtain

~~~math
           f(A)\ge\Phi_{c_*}(b_h)(e_h/h)|A|(1+z_h(A)/2).
~~~

By (3), $`H\le b_h\le hH\ll_R H^{3/4}`$. Thus the smaller Gaussian parameter $`c_*/(\exp(2b_h)-1)`$ is $\gg1/H$ and the [truncation estimate](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#how-much-the-truncation-costs) gives $`\Phi_{c_*}(b_h)=b_h(1-O_R(H^R))`$. Averaging this estimate for $f(A)$ with (4) after substitution proves (1).

## A submodular lower bound for negative log peak

The function $f$ is translation invariant by the unit condition. It is also submodular. For completeness take a finite family of sites and set $`C_i(x)=\cos(2\pi x_i)`$ on the character torus. In the integral defining $f$, replace the weights $`1_A(i)/4`$ by arbitrary $`t_i\ge0`$. The mixed derivative in two weights of the negative log integral is minus the covariance of $`C_i,C_j`$ under density proportional to $`\exp(\sum_k t_k C_k)`$.

That covariance is nonnegative. Use two independent copies $x,y$ and integrate $`(C_i(x)-C_i(y))(C_j(x)-C_j(y))`$ against the product density to get twice the covariance. In the Haar integral substitute $x=u+v$, $y=u-v$, which preserves Haar probability since the torus map is onto. With $`S_i(u)=\sin(2\pi u_i)`$ the unnormalized integral becomes

~~~math
    4\iint S_i(u)S_j(u)S_i(v)S_j(v)
              \exp\left(2\sum_k t_k C_k(u)C_k(v)\right)\,du\,dv.
~~~

The absolutely convergent exponential expansion gives a sum of squares with nonnegative coefficients. This proves the covariance claim. Integrating the mixed derivative inequality over squares of side $1/4$ yields diminishing increments and hence submodularity.

## Local equidistribution at the retained indices

Assume uniform exponential growth fails. Take the [retained minimizing prime inputs](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands) at the [retained dyadic indices](fourier-bias-and-entropy-on-arcs-of-positions.md#bounds-at-the-prime-minima). Write $n$ for the width, $x$ for the minimizing multiplier at its prime, $\alpha$ for the corresponding lift and $S$ for the full log binary count. Then $H\to0$ and $X=S-nH\ll nH^{1+33/100}$. All binary partitions on $`A\subseteq[0,n)`$ agree with those of the lift. Thus (1) applies at the prime.

Fix $K\gt0$ and take **all** sets $`A\subseteq[0,n)`$ satisfying

~~~math
    -\ln\max_w\Pr\left(\sum_{i\in A}X_i x^i=w\right)
                     \le H|A|+KnH^{1+33/100}.                        \tag{5}
~~~

In particular this includes sets with log binary count or Shannon entropy at most $`H|A|+O(X)`$ for a suitable fixed $K$. For a fixed Boolean combination $D$ of cyclic translates of such sets on $`[0,n)`$ and any interval $`I\subseteq[0,n)`$ we have, uniformly over the choices,

~~~math
 \boxed{\begin{gathered}
  \sum_{a\bmod q}
      \left|\#\{i\in D\cap I:i\equiv a\bmod q\}
                           -\frac{|D\cap I|}{q}\right|=o(n)
  \\ \text{uniformly through every cutoff }\quad
       q\le q_0,\qquad q_0=o\left(\frac{H^{-1-66/100}}{\ln^2(1/H)}\right).
 \end{gathered}}                                                      \tag{6}
~~~

In particular $`z_q(A)=o(1)`$ in this range whenever $`|A|\gg n`$ and (5) holds.

To prove (6), take $R=1$ in the bound on $f$ and choose an absolute $C$ large enough that the excess

~~~math
               E(V)=f(V)-H(1-CH)|V|
~~~

is nonnegative on every finite set. It is translation invariant and submodular, vanishes on the empty set and satisfies

~~~math
   H|V| z_q(V)\ll E(V)\sqrt{(1+BL)\ln(2+BL)}
~~~

for nonempty $V$ in the modulus range of (1). Every set in (5) has $`E(A)\ll_K nH^{1+33/100}`$, as does the whole interval by the estimate for $X$. The same upper bound holds for every subinterval. In fact the successive differences of $`E([0,v))`$ are nonincreasing by translation invariance and submodularity, hence nonnegative by nonnegativity at arbitrarily large widths on the lift.

Unions and intersections of boundedly many of these sets have the same upper bound up to a constant by submodularity and nonnegativity. Cyclic translates do too by cutting at the wrap into intervals and translating the pieces. For any such intersection $V$, including $I$, its discrepancy sum in (6) is therefore

~~~math
               \ll nH^{33/100}\sqrt{(1+BL)\ln(2+BL)}=o(n),
~~~

since $L\ll\ln(1/H)$ and $\ln(2+BL)\ll\ln(1/H)$ in the stated range. The empty set contributes zero. Inclusion–exclusion on the signed count vectors followed by the triangle inequality gives (6) for every fixed Boolean combination.

The [lattice estimate](covering-periodic-masks-by-translates-of-their-relations.md#what-the-lattice-bound-implies-for-ordinary-subset-sums) saves one logarithm in the cutoff under a small lattice excess assumption. Here the hypothesis involves only ordinary binary probabilities. For the full interval the residue counts already differ by at most one, so the uniform positive rate remains open.
