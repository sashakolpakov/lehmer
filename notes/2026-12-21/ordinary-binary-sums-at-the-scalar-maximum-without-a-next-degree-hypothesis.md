# Ordinary binary sums at the scalar maximum without a next-degree hypothesis

## A positive excess at a length fixed by the current measure

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, $P$ its minimal polynomial, and $h_d$ the smallest positive log Mahler measure through degree $d$ among algebraic units. Assume along a sequence that

~~~math
       H=\ln M(P)\to0,\qquad H<2h_d .
~~~

Write $L=\ln(1/H)$, $X=dH^{-1/3}L$, and $`c_*=1/(2\cdot 12^{1/3})`$. For independent fair bits $\epsilon_i$ put

~~~math
       Z_n=\sum_{i=0}^{n-1}\epsilon_i\alpha^i,\quad
       A_n=-\ln\max_y\Pr(Z_n=y),\quad
       S_n=\mathop{\mathrm{supp}} Z_n .
~~~

For any monic unit polynomial $G$ of degree $D$, let $f_G(s)$ be the log volume of its first $s$ coefficient shifts. Put $H_G=\ln M(G)$ and $E_G(s)=f_G(s)-sH_G$.

**Theorem.** At any integer length $n$ with $nH/X\to4$ we have

~~~math
 \boxed{\begin{aligned}
        A_n&\ge nH+(c_*-o(1))X,
        \\ A_n&\ge nH+\min\{E_P(n),X/3\}-o(X),
        \\ \ln |S_n|&\le nH+E_P(n)+o(X).
 \end{aligned}}                                                       \tag{1}
~~~

The second and third bounds give the value of the log count up to $o(X)$ whenever $E_P(n)\le X/3$. The hypothesis on the measure concerns only degrees through $d$. In particular this result applies to **every** strict degree record tending to measure one. The [earlier binary estimate at records](linear-binary-averages-at-a-degree-record.md#a-finite-width-at-which-the-degree-term-survives) imposed a lower bound at a larger degree to exclude additional nontorsion factors.

We will also show that at the maximizing multipliers of the [scalar observation test](a-logarithmic-number-of-extra-derivatives-from-scalar-observations.md), a translate of a block of ordinary binary sums meets the preceding block in at least $`\exp((c_*-o(1))X)`$ different residues if the gap fails. This statement uses only zero and one at each position.

## Which primes must be deleted

First assume $P$ is not of the form $P_0(T^a)$ with $a>1$. For every prime $q$, raising the roots of $P$ to the power $q$ is injective for sufficiently small $H$. Indeed all nonempty fibers have the same size $e$ by transitivity. The case $e=q$ gives the excluded substitution. If $2\le e<q$, write the roots of one fiber as $\lambda\zeta^a$ for distinct $a$ modulo $q$ and $\zeta$ a primitive $`q`$th root of unity. Replace the fiber by $\lambda\zeta^{\bar a}$, where $\bar a$ is the mean of these residues in the field with $q$ elements. An affine change in the labels preserves this construction. The resulting collection is Galois invariant. It consists of nontorsion units and has total log measure $H/e$, contradicting $H<2h_d$.

Here is the counting device that will also handle the extra factors. Let $S$ be any monic unit polynomial of degree $b$ consisting of $P$ once and nontorsion factors of log measure strictly below $h_d$, allowing repetitions of these latter factors. For an integer $q\ge1$ write $S_q$ for the monic polynomial obtained by raising every root to the power $q$ with multiplicities retained. From **any** finite list of primes we can delete at most $2b/d$ primes so that

* each remaining prime acts injectively on the distinct roots of $S$,
* the polynomials $S_1$ and all remaining $S_q$ are pairwise coprime.

For the first assertion partition the distinct roots into classes by root-of-unity quotient. In each class containing a pair of quotient order a prime $q$, draw just one edge with label $q$ for each such prime. This is a forest. A cycle would give a product of roots of unity of distinct prime orders equal to one, impossible by raising to the product of all orders but one.

Every label occurs in at least $d$ classes. Indeed its edge involves some root $\beta$ of an extra factor, since $P$ has no such pair. Choose one integer $u$ divisible by all the finite quotient orders. The number of classes meeting the conjugates of $\beta$ is the degree of $\beta^u$. The relative norm of $\beta$ down to $\mathbb Q(\beta^u)$ is a nontorsion unit, since its $`u`$th power is a positive power of $\beta^u$. Its log measure is at most that of $\beta$, by taking the positive parts of the sums of log moduli over the fibers. Thus $\deg(\beta^u)>d$. Every conjugate class has a pair of the given quotient order by Galois conjugacy. The total number of edges is at most $b$, proving the first deletion bound $b/d$.

For the second assertion assign each irreducible factor $R$ its positive absolute logarithmic height $a_R=H_R/\deg R$. The number of different factors is at most $b/d$. The numbers $\ln q$ for distinct primes are linearly independent over the rationals by unique factorization. Modulo the rational span of the $\ln a_R$, choose a maximal independent sublist of these prime logs. This discards at most $b/d$ more primes by the dimension formula. No equality $q a_R=q' a_{R'}$ can remain for distinct indices, including the index one. Since taking a power multiplies absolute logarithmic height by its exponent, this proves coprimality.

## A volume estimate with all the extra factors present

Suppose $G=SC$ has degree $D$, with $S$ as in the preceding section and $C$ any product of cyclotomic polynomials, allowing repetitions. Assume

~~~math
       D=O(X/L),\qquad H\le H_G\le 1.2H,\qquad E_G(n)=O(X).
~~~

We claim

~~~math
  \boxed{\begin{aligned}
        E_G(n)&\ge E_S(n)-o(X),
        \\ E_S(n)&\ge (c_*-o(1))b H_G^{-1/3}\ln(1/H_G).
  \end{aligned}}                                                       \tag{2}
~~~

In particular even a single additional nontorsion factor forces $b\ge2d$. Its cost in (2) exceeds $X/3$ by a fixed proportion.

We recall the [bounded density formula](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials). On the unit circle in turns let $V(y)=-\ln|2\sin(\pi y)|$, let $\mathcal B$ be the bilinear form with kernel $V$ and write $\mathcal E$ for its nonnegative quadratic form. For a polynomial $R$ of degree $a$, $\mu_R$ is the sum of the Poisson probabilities of its roots at their arguments and radii $\exp(-|\ln|z||)$, including point masses. At $s/a$ sufficiently large,

~~~math
 \begin{aligned}
     \mathcal L_R(s)
        &=\max_{0\le\nu\le s+a,\ \int\nu=a}
                   \left(\mathcal B(\mu_R,\nu)-\tfrac12\mathcal E(\nu)\right)
                \in[E_R(s),E_R(s)+a/2],
     \\ V*\nu_R&\le V*\mu_R+\delta_R,\qquad
     \mathcal L_R(s)=s\delta_R+\tfrac12\mathcal E(\nu_R)
 \end{aligned}                                                       \tag{3}
~~~

for a maximizing density $\nu_R$ and $\delta_R\ge0$. Use zero for the constant one. By the [width estimates (6)–(8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error),

~~~math
        s\delta_R\ll \frac{E_R(s)+a}{\ln(s/a)},\qquad
        E_R(w)-E_R(s)
          \ll a+\frac{1+\ln(w/s)}{\ln(s/a)}(E_R(s)+a)
                        \quad(w\ge s).
~~~

We will also use the [folded resultant comparison (8)](linear-binary-averages-at-a-degree-record.md#a-lower-bound-for-the-finite-excess) for coprime monic unit polynomials,

~~~math
       \mathcal B(\mu_A,\mu_B)
           \le (\deg A)H_B+(\deg B)H_A-\ln|\mathop{\mathrm{Res}}(A,B)|.
                                                                         \tag{4}
~~~

### Bounding both pieces separately

Put $Y=H_G^{-2/3}\ln(1/H_G)$. Keep the primes through $K Y$ after the deletions above, where $K$ is a sufficiently large fixed constant. The number removed is $O(H^{-1/3})=o(Y/\ln Y)$. In particular a growing number remain in $[Y,2Y]$.

At any remaining $q\in[Y,2Y]$ form the powered layers $G_i$ for $1\le i\le q$, taking at each output the $`i`$th largest multiplicity in its $q$ preimages, zeros included. Here a subscript on $G$ denotes a layer, while a subscript on $S$ denotes the whole powered polynomial. The [interleaving bound (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) at width $2n$ gives

~~~math
        \sum_i E_{G_i}(n)\le E_G(2qn)+DqH_G=O(X).                     \tag{5}
~~~

Indeed $n/D\gg1/H$ so the width estimates apply. Only $G_1$ has nontorsion roots, precisely $S_q$. The interior layers $G_2,\ldots,G_{q-1}$ all equal $J_q$, with multiplicity $a_{qj}$ at each primitive root of order $j$ if $a_j$ is its multiplicity in $C$. In particular $\deg J_q\le D/(q-1)$ and $E_{J_q}(n)\ll X/q$. There is an exact identity

~~~math
            \frac{S_q(T)}{S(T)}
              =\frac{G_1(T)G_q(T) J_q(T^q)}
                           {G(T) J_q(T)^2}.                           \tag{6}
~~~

Indeed when $q\nmid j$ the preimage multiplicities are one $a_j$ and $q-1$ copies of $a_{qj}$, and when $q\mid j$ they are all $a_{qj}$. Substitution in $J_q(T^q)$ contributes respectively $a_{qj}$ and $a_j$. This cancels every cyclotomic multiplicity.

By splitting shifts into residue classes, $E_{J_q(T^q)}(n)\le q E_{J_q}(n)$. Thus all terms on the right of (6) have $\mathcal L(n)=O(X)$. The [coprime quotient estimate (4)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) applies to the left, since $S_q,S$ are coprime and $b(q+1)H_G=o(X)$. It gives $E_S(n)+E_{S_q}(n)=O(X)$. Testing the difference of the log moduli for $G,S$ by the same estimate gives $E_C(n)=O(X)$. All degrees used here are $O(D)$.

### Removing the cyclotomic part in the lower bound

Use $\nu=\nu_S$ from (3) at $n$. Let $\rho_q$ be its pushforward by multiplication by $q$ in turns for each retained prime in $[Y,2Y]$. This averages the density over the preimages, so the cap is preserved. Summing the potential bound over the preimages gives

~~~math
                    V*\rho_q\le V*\mu_{S_q}+q\delta_S,
~~~

since $\sum_{l=0}^{q-1}V((y+l)/q)=V(y)$. Here $\delta_S\ll X/n\ll H$. Testing (3) for $S_q$ with $\rho_q$ yields $\mathcal E(\rho_q)\le 2\mathcal L_{S_q}(n)+2bq\delta_S=O(X)$. For distinct retained primes the two potential bounds and (4) give $\mathcal B(\rho_q,\rho_{q'})\le C_0 bYH=o(X)$. Thus their average $\rho$ has $\mathcal E(\rho)=o(X)$.

As in the [common density argument](../2026-12-19/the-cyclotomic-excess-at-a-slow-binary-minimum.md#testing-an-arbitrary-cyclotomic-part), $C(T)$ divides $C(T^q)J_q(T^q)$. This uses the first polynomial at roots of order prime to $q$ and the second at the other roots. The cyclotomic quotient is coprime to $S$, of degree $O(qD)$. Its pairing with $\nu$ is at most $O(qD(H_G+\delta_S))=o(X)$ by (4). Hence

~~~math
          \mathcal B(\nu,\mu_C)\ge
          \mathcal B(\rho_q,\mu_C)+\mathcal B(\rho_q,\mu_{J_q})-o(X).
~~~

Replace each root measure on the right by its optimizer at $n$ using (3), paying at most $O(bX/n)=o(X)$. Average and use Cauchy–Schwarz. For $C$ use $\mathcal E(\rho)=o(X)$ and for $J_q$ use $\mathcal E(\nu_{J_q})\ll X/q$. We conclude $\mathcal B(\nu,\mu_C)\ge-o(X)$. Now $\nu+\deg C$ is an admissible test in (3) for $G$. The constant has zero pairing with all measures. Since $D=o(X)$ this proves the first line of (2).

### Paying for the whole nontorsion degree

For all retained primes $q\le K Y$ and for $q=1$, use $S_q$ at $s_q=\lfloor n/q\rfloor-b$ shifts. Since $n/(KYD)\gg H^{-1/3}/L$, we have $\ln(s_q/b)\gg L$. By injectivity the first powered layer of $S$ is $S_q$ and all other layers are one. Interleaving, now at width $\lfloor n/q\rfloor$, gives

~~~math
                 E_{S_q}(s_q)\le E_S(n)+bqH_G .
~~~

For the corresponding optimizer $\nu_q$, (3) and the bound on $\delta$ give uniformly

~~~math
       \mathcal E(\nu_q)\le 2E_S(n)+O(b),\qquad
       \delta_{S_q}\ll X q/(nL)=o(qH_G).
~~~

The powered polynomials are pairwise coprime, and $S_q\equiv S\bmod q$ for prime $q$, by the symmetric coefficient identities in characteristic $q$. Thus $`|\mathop{\mathrm{Res}}(S,S_q)|\ge q^b`$, including all multiplicities. For distinct retained indices $i,j$ including one, apply the two potential bounds and (4) to get

~~~math
           \mathcal B(\nu_i,\nu_j)
            \le (1+o(1))b(i+j)H_G-\ln|\mathop{\mathrm{Res}}(S_i,S_j)|.
~~~

Give index one weight $l$ and the primes nonnegative weights $w_q$. Write $W=l+\sum w_q$, $U=l+\sum q w_q$, $J=l^2+\sum w_q^2$. Nonnegativity of the energy of the weighted sum gives

~~~math
     (2E_S(n)/b+O(1))J
           \ge 2l\sum w_q\ln q-2(1+o(1))H_G W U .                    \tag{7}
~~~

These are precisely the [finite energy inequality (9)](linear-binary-averages-at-a-degree-record.md#a-lower-bound-for-the-finite-excess) and [weight optimization at parameter zero](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights), with $H_G$ in place of $H$. To check the omissions, the weights there are supported in $[0,KY]$ for a fixed $K$, with $w_q=O((\ln Y)/Y)$. Omitting $o(Y/\ln Y)$ indices changes $W$ by $o(1)$, $U$ by $o(Y)$, $\sum w_q\ln q$ by $o(\ln Y)$, and $J$ by $o((\ln Y)/Y)$. All leading terms are preserved. Substitution yields

~~~math
            \frac{2E_S(n)}b\ge
                    (12^{-1/3}-o(1))H_G^{-1/3}\ln(1/H_G),                       \tag{8}
~~~

proving (2).

## The binary peak

Keep the assumption excluding pure substitutions for now. Use $\lambda=\sqrt H$ and the cost

~~~math
       C(j)=\min_{M\subseteq\Lambda_j}
       \big\{\ln\det M+\lambda(j-\mathop{\mathrm{rank}}M)\big\},\qquad
       \Lambda_j=\{f\in\mathbb Z[T]:\deg f\lt j,\ P\mid f\}.
~~~

We use Euclidean coefficient coordinates, determinant in the span and zero lattice determinant one. Fourier inversion on the character group of $\mathbb Z[\alpha]$ bounds the largest binary atom by the integral of the product of the absolute cosines of the half phases. Since $|\cos(u/2)|\le e^{-(1-\cos u)/4}$, the [scalar bound (3) on arbitrary lists](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets) with auxiliary integer $\lfloor1/H\rfloor$ gives

~~~math
                              A_n\ge(1-o(1))C(n).                      \tag{9}
~~~

Indeed the parameter $(\ln\lfloor1/H\rfloor)^{-6}$ is eventually below $1/4$ and the allowed threshold is at least $\lambda$.

If $C(n)>nH+X/3$, this proves both lower bounds in (1). Suppose otherwise. Write $M_j$ for the minimizing lattice of greatest rank and $k_j$ for its codimension. The [nesting and increment argument](the-full-fitting-lattice-at-twice-the-minimum.md#widths-with-equal-codimension) gives

~~~math
          C(j+1)-C(j)\ge H,\qquad M_j+T M_j\subseteq M_{j+1}.
~~~

In particular $k_j\le C(n)/\lambda=O(n\sqrt H)$ at $j\le n$. On $3n/4\le j\le n$ the lattices are nonzero, so the codimensions are nonincreasing. There is some $3n/4\le j<n$ with $k_j=k_{j+1}$. By the [consecutive-width argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), $M_j$ consists of the fitting multiples of a primitive integer polynomial $G$ of degree $D=k_j$, with nonzero end coefficients. It is divisible by $P$. The lattice is saturated since the ambient relation kernel is saturated. Consequently

~~~math
 \begin{aligned}
      X/3&\ge C(n)-nH\ge C(j)-jH
         \\ &=(\lambda-H)D+(j-D)(H_G-H)+E_G(j-D).
 \end{aligned} \tag{10}
~~~

Here $f_G$ and $H_G$ have the same definitions for a primitive polynomial. All terms on the right are nonnegative by Jensen applied to the successive real multiples of $G$ with multiplier monic. As $D=o(n)$ and $nH\sim4X$, this gives $H_G\le(1+1/9+o(1))H<1.2H$. Thus $G$ is monic up to sign with unit constant coefficient. Every additional nontorsion factor has log measure at most $0.2H<h_d$ eventually.

The [disjoint block bound](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#a-multiple-with-one-prescribed-factor) gives

~~~math
             (D/2)\ln\lfloor j/D\rfloor\le f_G(j-D)=O(X).
~~~

As $D=O(n\sqrt H)$ we obtain $D=O(X/L)$. The width estimate following (3) gives $E_G(n)=E_G(j-D)+o(X)$. Apply (2). If $S$ had any extra nontorsion factor it would have degree at least $2d$, so

~~~math
          E_G(j-D)\ge (2c_*\,1.2^{-1/3}-o(1))X>X/3,
~~~

contradicting (10). Thus $S=P$. By (2) and (10),

~~~math
           C(n)-nH\ge E_P(n)-o(X)\ge(c_*-o(1))X .
~~~

Equation (9) proves the lower estimates. The upper bound on the support follows from the [projection of the binary cube](linear-binary-averages-at-a-degree-record.md#returning-to-the-two-finite-counts). Explicitly, the projection lattice off the relation space has covolume $e^{-f_P(n-d)}$. The first $d$ projected coordinate vectors are a basis by monic division. Add their half-open cell to each projected word, taking one per reading. These disjoint translates lie in the projection of $[0,2]^n$, of volume at most $2^d\binom nd^{1/2}$ by the zonotope formula and Cauchy–Binet. Thus the log support is at most $f_P(n-d)+O(d\ln(2n/d))\le nH+E_P(n)+o(X)$.

For a general $P$, write $P(T)=P_0(T^a)$ for $a$ maximal. Then $P_0$ is irreducible with degree $d/a$, the same measure, and $h_{d/a}\ge h_d$. Thus $H<2h_{d/a}$. The powers $1,\ldots,\alpha^{a-1}$ are linearly independent over $\mathbb Q(\alpha^a)$ by the degree formula. The $a$ residue classes of positions give independent sums with their tuple determined by the total. The negative log peaks therefore add, each at least that of the word of length $w=\lfloor n/a\rfloor$ at $\alpha^a$. This length satisfies the same asymptotic condition with $X/a$ in place of $X$. Splitting shifts by residue class and using concavity gives

~~~math
         E_P(aw)=a E_{P_0}(w),\qquad
         E_P(n)\le a(1+1/w)E_{P_0}(w).
~~~

Consequently $\min(E_P(n),X/3)\le a\min(E_{P_0}(w),X/(3a))+o(X)$. The rounding loss $aH$ is $o(X)$. The support upper bound already applied in all cases. This proves (1).

## Two consecutive binary blocks in the prime cycle

Take any maximizer of either count in the [scalar test](a-logarithmic-number-of-extra-derivatives-from-scalar-observations.md#the-prime-cycle-and-the-change-of-coordinates) at $k$, including ties from the ceiling. Use its dimension $d=m$ and put $r=dk$. Assume $h_k\to0$. The polynomial at the maximizer has $h_k\le h_d\le H\le h_k+O((\ln k)/k)$ by (5)–(6) there. Since $h_k\gg(\ln\ln k/\ln k)^3$ by the [degree bound (2)](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights), we have $H\sim h_d\sim h_k$ and $n=\lceil4 X/H\rceil=o(r)$. Every binary partition by equal sums through length $2r$ is unchanged on reduction. Indeed a nonzero difference at $\alpha$ has absolute norm at most $(2r)^d e^{2rH}<p$, since $p$ has $k^4$ bits. The converse is monic division. Thus (1) applies to the ordinary binary count at this same prime and multiplier.

Write $\mathcal H_s$ for the entropy in nats of the ordinary binary sum on the first $s$ positions, and $S_r$ now for its support in the prime cycle. We have

~~~math
 \boxed{\begin{aligned}
    2\mathcal H_r-\mathcal H_{2r}&\ge(c_*-o(1))X,
    \\ \max_{z\in\mathbb F_p}|S_r\cap(z-x^r S_r)|
                              &\ge \exp\big((c_*-o(1))X\big).
 \end{aligned}}                                                       \tag{11}
~~~

Indeed $\mathcal H_s-\mathcal H_{s-1}$ is the information in the sum about the first bit, since the other terms are a scaled independent word. These increments decrease by data processing when one adds the next independent summand. Concavity gives

~~~math
    2\mathcal H_r-\mathcal H_{2r}
        \ge\frac{r}{r-n}\left(\mathcal H_n-\frac nr\mathcal H_r\right).
~~~

The embedding count gives $\mathcal H_r\le rH+O(d\ln k)$. For example, the projection bound above and [Hadamard's upper bound (3)](a-logarithmic-number-of-extra-derivatives-from-scalar-observations.md#the-cost-of-the-finite-window-is-logarithmic-per-position) give this directly. Now $(n/r)d\ln k=o(X)$ since $\ln k=o(kH)$. Use $\mathcal H_n\ge A_n$ in (1).

For independent ordinary subset sums $U,V$ of length $r$, the expression on the first line of (11) equals the entropy of $U$ conditional on $U+x^r V$. Given total $z$ its support is contained in the intersection on the second line, proving the bound. Subtracting one fixed member of that intersection gives the same lower bound for

~~~math
                       |(S_r-S_r)\cap x^r(S_r-S_r)|.
~~~

Thus even with no repetitions inside either binary sum there must be a large overlap at every scalar maximizer in the vanishing case. The rate in (1) can still tend to zero. Neither (1) nor (11) supplies a uniform exponential rate.

## Keeping the gain at all longer lengths

Continue with the algebraic unit, $nH/X\to4$ and $H<2h_d$. The same excess gives an absolute, dimension-independent error per further position. Uniformly for all $w\ge n$,

~~~math
       \boxed{\displaystyle
        A_w\ge w H+(c_*-o(1))X-
                   O\left((w-n)\sqrt H\,e^{-\pi^2/(16H)}\right).}      \tag{12}
~~~

If $E_P(n)\le(1/3+o(1))X$, then for an absolute $a>0$,

~~~math
       \boxed{\displaystyle
         A_w=wH+E_P(w-d)+o(X)+O\left(w\sqrt H\,e^{-a/H}\right).}       \tag{13}
~~~

The same formula holds for Shannon entropy and every Rényi entropy of order at least one. In particular for $n\le w\le d\exp(a/H)$ the last error is $o(X)$.

To verify this, write $v_i$ for the integral power-basis vector of $\alpha^i$. On the $d$-torus with Haar probability use the integral

~~~math
       I_w=\int\exp\left(-\frac{\pi^2}2
                       \sum_{i=0}^{w-1}\|v_i^{\mathsf T}y\|^2\right)\,dy
~~~

where the norms are distances to integers. We have $A_w\ge-\ln I_w$ by Fourier inversion and the absolute cosine upper bound. In the proof of (9) the same lower bound holds for $-\ln I_n$, since $`(\pi^2/2)\|u\|^2\ge(1-\cos(2\pi u))/4`$. The pure substitution argument also applies to this integral, by grouping the power basis in residue classes and factoring Haar probability. Hence both lower estimates in (1) hold for $-\ln I_n$.

For $i>n$ put $r_i=f_P(i-d)-f_P(i-d-1)\ge H$. These are exactly the log volume increments of the power-basis columns by complementary minors. By the [truncated Gaussian estimate (1) and its tail (3)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list),

~~~math
       \ln(I_{i-1}/I_i)\ge\Phi_{\pi^2/2}(r_i)
          \ge\Phi_{\pi^2/2}(H)
          \ge H-O(\sqrt H\,e^{-\pi^2/(16H)}).
~~~

Summation proves (12). For (13), concavity gives $r_i\le H+E_P(n-d)/(n-d)\le 2H$ eventually. Thus the same truncation estimate at $r_i$ loses at most $O(\sqrt H e^{-\pi^2/(32H)})$. Summing the full increments and using $E_P(n)\ge E_P(n-d)$ proves the lower side of (13). For the upper side, projection off the relation space gives Shannon entropy at most $f_P(w-d)+O(d)$ by [the dual lattice entropy estimate (5)](trading-long-runs-for-ordinary-binary-subset-sums.md#reading-the-binary-words-on-the-dual-lattice). Here the projected word determines the reading and $d=o(X)$. This proves (13), for example with $a=\pi^2/32$.

One sufficient condition for (13) is

~~~math
       H\left(\frac{\ln d}{\ln\ln d}\right)^3\le8+o(1).
~~~

Indeed $X\ge(3/2-o(1))d\ln d$ by substitution, while $\ln(n+d)\sim\ln d$ by the degree bound. Thus [the embedding determinant estimate](linear-binary-averages-at-a-degree-record.md#determinants-and-reductions-at-this-width) gives $E_P(n)\le(1/2+o(1))d\ln d\le(1/3+o(1))X$. The finite-cycle versions of (12) and (13) hold whenever the binary partitions lift through length $w$, in particular through $2r$ for the inputs of (11).
