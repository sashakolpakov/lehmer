# Prescribing bits and controlling conditional bias in torus lifts

The [simultaneous lifting theorem](one-binary-array-lifting-arbitrary-torus-data-on-every-coordinate-line.md#the-integer-equations) gives binary solutions with exactly fair marginals for every target at a sufficiently small log measure. Here we prescribe an arbitrary finite pattern, and in a separate estimate prescribe one bit while keeping **all other bits** close to fair. The size of the tested box does not enter either bound. A [sparse correction on periodic sets](sparse-torus-coding-with-nearly-independent-binary-solutions.md#results) gives stronger estimates under small log measure, including a bound for all finite sets regardless of diameter. [Mixing laws over primes](#a-single-law-on-all-small-sets-of-sites) controls higher moments on intervals of growing length.

## Finite statements

Let $`P(X)=\sum_{j=0}^d p_jX^j`$ be monic irreducible integral with $`|p_0|=1`$ and a root of modulus greater than one. Put $H=\ln M(P)$ and $`S_i f(n)=f(n-e_i)`$. Write $Q=[0,L)^a\cap\mathbb Z^a$ with positive integers $a,L$, and take any integer $r\ge1$. For each axis $i$ the given real array $`c_i`$ takes values in $[0,1)$ with $`P(S_i)c_i`$ integral wherever the arguments lie in $Q$.

A solution at bound $K$ is a binary array $b$ and integer arrays $`n_i`$ on $Q$ with

~~~math
     |n_i|\le K,\qquad P(S_i)(c_i+n_i)=b\quad(1\le i\le a)
~~~

wherever all arguments lie inside. Call dimension $m$ admissible with bound $C$ if every collection of phase arrays $`z_i`$ on $\mathbb Z^m$ satisfying $`P(S_i)z_i=0`$ modulo one lifts to real arrays $`u_i`$ of sup norm at most $C$ with $`P(S_i)u_i`$ all equal to a common binary array. In particular $mH\le1/50$ suffices for some $C=C(P,m)$.

**Prescribed patterns.** If dimension $ar$ is admissible and the integer $k\ge1$ satisfies

~~~math
              r\big(-\ln(1-2^{-k})\big)\gt k\ln2,                    \tag{1}
~~~

then on any $k$ sites of $Q$ **all** $2^k$ patterns extend to solutions. The bound $K$ depends only on $P,C,k$. For $a=1$ one can therefore prescribe any $`k\le (1-\epsilon)\log_2(1/H)`$ bits for each fixed $0\lt\epsilon\lt1$ and all sufficiently small $H$.

**One prescribed bit.** Suppose dimension $2ar$ is admissible. For any site $o\in Q$ and either value of $`b_o`$, there is a probability law on solutions with that bit fixed such that

~~~math
            \boxed{\displaystyle
                |\mathbb E(2b_x-1)|\le 1/\sqrt r
                                    \quad(x\in Q\setminus\{o\}).}    \tag{2}
~~~

Here $K$ depends only on $P,C$. Mixing the two laws equally gives an exactly fair pivot $`b_o`$. With $`X_x=2b_x-1`$ this law satisfies simultaneously

~~~math
         |\mathbb E X_x|+|\mathbb E X_oX_x|\le1/\sqrt r
                                                  \quad (x\ne o),    \tag{3}
~~~

since the left side is the larger absolute conditional mean. For example $a=1$ and $r=\lfloor 1/(100H)\rfloor$ give error $O(\sqrt H)$. The law can depend on the pivot.

## Changing the target at selected bits

There is a bounded real sequence $g$ on $\mathbb Z$ with $`P(S)g=\mathbf1_{\{0\}}`$. Indeed expand $1/P(z)$ by partial fractions. At a root of modulus at least one use the Taylor expansion, and at a root of modulus less than one use negative powers. The coefficients are bounded even at the unit circle since all roots are simple. Conjugate terms pair to give real coefficients. Multiplication by the polynomial gives the stated identity. Set $`G=\|g\|_\infty`$.

Extend the data $`c_i\bmod1`$ to arrays $`z_i`$ on $\mathbb Z^a$ by the recurrence on each line. If $L\lt d$, first fill out $d$ consecutive phases arbitrarily. For any integer array $f$ supported on at most $k$ sites of $Q$ with entries in $`\{0,1,-1\}`$, let $`g_i*f`$ denote convolution by $g$ along axis $i$. We can prescribe the modified data

~~~math
                   z_i+(g_i*f)\bmod1 .
~~~

Indeed $`P(S_i)(g_i*f)=f`$ is integral and $`\|g_i*f\|_\infty\le kG`$. If a binary solution $B$ of the modified system has $B-f$ binary too, subtract the correction from the lifts to obtain the original data and bits $B-f$. This changes the lift bound by at most $kG$.

## A forbidden assignment on every line

Let $J\subseteq Q$ have size $k$, with specified pattern $w$ in binary digits. Use $r$ blocks of $a$ axes on the lattice. Inside $J^r$ a line means varying one block over $J$ with the others fixed. Each line belongs to an entire $a$-dimensional slice. On each such slice prescribe a separate modified system as above with $f=v-w$ on $J$, zero elsewhere, where $v$ is a pattern chosen for that line. All these prescriptions are independent since the equations in a block concern its own axes. Use zero phases on unspecified slices.

If a joint solution agrees with $v$ on even one line, undoing its modification gives the desired solution on $Q$ with $K=\lceil C+kG+1\rceil$. There are choices of the $v$ for which every binary coloring agrees on at least one line. Indeed, choosing each $v$ independently and uniformly, the expected number of colorings avoiding all matches equals

~~~math
                  2^{k^r}(1-2^{-k})^{r k^{r-1}}\lt1
~~~

by (1). Here the independence is in the prescriptions, even when the lines intersect. This proves the first assertion.

## Conditional means from signed stars

Fix a prescribed pivot digit $`b_o`$. We show that the following bound works in (2),

~~~math
          K_0=\lceil C+1+1/|P(1)|\rceil,\qquad K=K_0+\lceil G\rceil+2 .
~~~

When $Q$ consists of only the pivot, the first assertion with $k=1$ and $2r$ blocks gives the result. Otherwise we use the freedom to choose which digit at the pivot allows us to undo a modification.

Fix any nonzero real test vector $w$ on $`Q\setminus\{o\}`$, normalize it by $`\sum |w_x|=1`$, and discard zero entries. Put $`p_x=|w_x|`$, $`\sigma_x=\mathrm{sign}(w_x)`$ on the remaining set $J$. Use the probability measure $\mu$ on $`U=J\cup\{o\}`$ giving mass $1/2$ at $o$ and $`p_x/2`$ at $x$. In the $r$ blocks of $a$ axes consider all slices varying block $i$ with the other blocks fixed at $y\in U^{r-1}$. Define

~~~math
                \eta_i(y)=(-1)^{\#\{j\lt i:y_j\ne o\}},
~~~

where the coordinates retain their original labels. On this slice prescribe the modified data with correction $`v_i(y)-b_o`$ at the pivot and zero elsewhere, where $`v_i(y)=(1+\eta_i(y))/2`$. Use zero phases on all other slices.

By the [unbiased finite-box theorem (8)](one-binary-array-lifting-arbitrary-torus-data-on-every-coordinate-line.md#unbiased-binary-solutions-on-every-finite-box), admissibility in dimension $2ar$ gives a joint solution law on $Q^r$ whose spins $B$ have zero mean at every site. Its integer carries are bounded by $`K_0`$ when we use phase representatives in $[0,1)$. Thus the real lifts are bounded by $`K_0+1`$.

For a fixed slice abbreviate its spins by $`B_x`$ for $x\in U$. Condition on $`B_o=\eta_i(y)`$, an event of probability $1/2$. Subtracting the pivot modification now gives a solution on $Q$ with the prescribed digit and original phases. Its real lifts are bounded by $`K_0+1+G`$, so subtracting the original $`c_i`$ gives integer carries bounded by $K$. At each $x\in J$ the expected spin is

~~~math
         \mathbb E\big[B_x(1+\eta_i(y)B_o)\big]
                  =\eta_i(y)\mathbb E[B_xB_o].
~~~

Choose the slice uniformly in $i$ and by $\mu^{r-1}$ in $y$, using the indicated conditional law for each slice. To bound the expected test value of this mixture, use the following operators on $L^2(U,\mu)$,

~~~math
   (Af)(o)=\sum_{x\in J}p_x\sigma_x f(x),\qquad
   (Af)(x)=\sigma_x f(o)\quad(x\in J),\qquad
   (Df)(z)=(-1)^{\mathbf1_{z\ne o}}f(z).
~~~

The matrix $A$ is self-adjoint of norm one by the choice of $\mu$. Also $D$ is a self-adjoint isometry with $DA=-AD$. On $L^2(U^r,\mu^r)$ let

~~~math
               A_i=D^{\otimes(i-1)}\otimes A\otimes I^{\otimes(r-i)} .
~~~

The operators $`A_i`$ anticommute pairwise and are self-adjoint contractions. Hence

~~~math
            \left\|\sum_{i=1}^r A_i\right\|^2
                  =\left\|\sum_{i=1}^r A_i^2\right\|\le r .
~~~

For each realization of the spin field on $U^r$, $`\langle B,A_iB\rangle`$ equals the $\mu^{r-1}$ average of $`\eta_i(y)\sum_{x\in J}w_x B_o B_x`$ over slices, by expanding the two ends of the star at $o$. The expected test value on the conditional mixture is thus

~~~math
             \frac1r\,\mathbb E\left\langle B,\sum_i A_iB\right\rangle ,
~~~

of absolute value at most $1/\sqrt r$ since $`\|B\|_2=1`$.

The mixture so far can depend on $w$. The compact convex set of possible spin mean vectors on $`Q\setminus\{o\}`$ must intersect the cube of radius $1/\sqrt r$ in sup norm. Otherwise strict separation would give a test of $\ell^1$ norm one whose mean exceeds $1/\sqrt r$ for every solution law, contradicting the construction. This proves (2).

## A sufficient obstruction in one dimension

For every sufficiently small $H$, the case $a=1$ of (2) requires a solution law after prescribing either pivot value with all other biases at most $\sqrt{200H}$. Thus the following purely finite-dimensional obstruction would be sufficient for a uniform gap. For some absolute $\eta\gt0$, at every polynomial in the stated class and every integer bound $K$, find one legal interval of phases, one prescribed pivot digit and a real test of $\ell^1$ norm one on the remaining positions such that every solution at that bound with the specified digit has test value on the spins at least $\eta$. It suffices to establish this for $H$ sufficiently small. Finding such a uniform separation remains open.

## Independent residue classes and higher moments

A different construction gives a single law controlling many higher moments. Fix an integer $m\ge2$ with $amH\le1/200$. There is a bound $K=K(P,a,m)$ such that for every box $Q$ and every legal target the binary solutions have a law with

* all sites individually fair,
* the $m^a$ subarrays on the distinct residue classes modulo $m$ mutually independent,
* Shannon entropy at least $`|J|/200`$ nats on **every** set $J\subseteq Q$.

The independence is between entire residue classes. There is no degree assumption on powering.

Let $\alpha$ be a root of $P$, let $F$ be the minimal polynomial of $\alpha^m$, and write $`H_F=\ln M(F)`$. We have $`0\lt H_F\le mH`$, since each conjugate of $\alpha^m$ occurs at least once among the powers of the conjugates. Put

~~~math
                         R(X)=F(X^m)=P(X)G_0(X).
~~~

As before, extend each $`c_i\bmod1`$ to a phase array $`z_i`$ on the full lattice. Solve $`G_0(S_i)w_i=z_i`$ modulo one separately on every line. This is possible by solving in both directions using the unit ends of $`G_0`$, including the constant case. We have $`R(S_i)w_i=0`$ modulo one.

The system for $R$ splits into separate systems for $F$ on the residue sublattices modulo $m$ in all coordinates. With $`s=\lfloor1/(100H_F)\rfloor`$ we have

~~~math
                   (2a+s)H_F\le1/50,\qquad sH_F\ge1/200.
~~~

Thus the [unbiased solution theorem (8)](one-binary-array-lifting-arbitrary-torus-data-on-every-coordinate-line.md#unbiased-binary-solutions-on-every-finite-box) for $F$ supplies a law on bits and lifts on each residue sublattice. On that sublattice the bit means are $1/2$ and the entropy on each finite subset is at least its size divided by $200$. To obtain these laws simultaneously on the full sublattices take diagonal limits of the finite laws on increasing cubes on the bits and bounded integer carries. The bounds persist by continuity of finite entropy.

Take the **independent product** over residue classes. Assembled back on the original lattice, the real lifts $`U_i`$ have $`U_i\bmod1=w_i`$ and $`R(S_i)U_i=b`$ for their common bit array $b$. Consequently

~~~math
           u_i=G_0(S_i)U_i,\qquad
           u_i\bmod1=z_i,\qquad P(S_i)u_i=b .
~~~

The transformation mixes the lifted coordinates while preserving each bit. Independence gives the entropy bound. If $C'$ bounds the real lifts for $F$, the integer carries for $P$ are bounded by $`\lceil C'\|G_0\|_1+1\rceil`$, using the sum of absolute coefficients.

## A single law on all small sets of sites

Take $aH$ sufficiently small, put $M=1/(400aH)$ and average the preceding laws over all primes $M\lt m\le 2M$, with the maximum of their finitely many integer bounds. This one law has the same fairness and entropy bounds by concavity. For any nonempty set $J$ of $k$ distinct sites,

~~~math
 \boxed{\begin{aligned}
       \left|\mathbb E\prod_{x\in J}X_x\right|
             &\ll (k-1)aH\ln L,
       \\ d_{\rm TV}\left(\mathcal L((b_x)_{x\in J}),
                          \mathrm{Unif}(\{0,1\}^J)\right)
             &\ll k(k-1)aH\ln L .
 \end{aligned}}                                                      \tag{4}
~~~

Indeed two different sites agree modulo $m$ only if $m$ divides a fixed nonzero coordinate difference. At most $\ln L/\ln M$ primes in this range can do so, out of $\gg M/\ln M$ by the prime number theorem. If a fixed first site in $J$ is alone in its residue class among the sites of $J$, independence and fairness give spin product mean zero. A union bound over the other $k-1$ sites proves the first estimate. If all sites are in distinct classes their joint law is exactly uniform. A union bound over pairs proves the second estimate.

For example when $aH\ln L\to0$, all pairs are asymptotically independent uniformly in their separation. The same law tends to uniform on every choice of $k$ sites with $k^2aH\ln L\to0$. In this range, on any **one** prescribed set of $k$ sites the bits can be exactly independent and fair by choosing a prime separating those sites. For arbitrary lengths (2) still controls all second moments involving one prescribed pivot. A uniform obstruction to these laws remains open.
