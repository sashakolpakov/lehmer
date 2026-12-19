# Native coverings for products of two binary words

A product of two signed words gives a residue in a finite ring after choosing a polynomial and a modulus. **Concentration in a single residue class gives a lower bound for the fraction of products caught by one translate of the longer word.** The converse uses a possibly different polynomial. The two polynomials come from the same list of divisors, by minimizing at two different alphabet sizes.

First we give the list and the costs. The error in this calculation is uniform over **every alphabet and every ideal**. The application to products starts at [the finite congruence test](#a-finite-congruence-test-for-products).

## All digit sizes in an ideal quotient

Let $\alpha$ be a nontorsion algebraic unit and $O=\mathbb Z[\alpha]$. Let $A$ be the set of subset sums of $1,\alpha,\ldots,\alpha^{m-1}$. For positive integers $L$ the set $LA$ uses digits from zero through $L$. Write

~~~math
 S=\ln|A|,\qquad s=S/m,\qquad Q_A=2S-\ln|A+\alpha^m A|,
 \qquad V=\ln(1/s),\qquad E=\frac{\ln(2+V)}{1+V}.
~~~

Assume $s$ sufficiently small. Let $F$ be the [full gcd](all-ideals-at-a-single-slow-binary-word.md#two-lattice-costs-in-one-metric) at threshold $\ln\sqrt2$, $f=\deg F$. For each monic divisor $G$ of $F$ put $g=\deg G$. Write $Z_G$ for the image of $[-1/2,1/2]^m$ under taking polynomial remainders modulo $G$, in the integral power basis. Set $`v_G=\ln\mathop{\mathrm{vol}} Z_G`$, with $v_1=0$.

For an ideal $\mathfrak a$ of $O$, including zero, let $\pi$ be reduction and define

~~~math
 \Phi_{\mathfrak a}(t)=
    \min_{G\mid F}\left\{v_G+g t+
                \ln|\pi(G(\alpha))\,\pi(O)|\right\}.
~~~

The last term uses the cardinality of the image ideal and may be infinite. At the zero ideal the minimum runs over the multiples of the minimal polynomial of $\alpha$. In a prime field it is the smaller of the log field size and the minimum of $v_G+gt$ over $G$ vanishing at the given scalar.

**Theorem 1.** Simultaneously for all $\mathfrak a$ and $L\ge1$,

~~~math
 \boxed{\begin{aligned}
       \ln|\pi(LA)|&=\Phi_{\mathfrak a}(\ln L)+O(E Q_A),
       \\ \ln\max_y |LA\cap\pi^{-1}(y)|
        &=\Phi_{0}(\ln L)-\Phi_{\mathfrak a}(\ln L)+O(E Q_A).
 \end{aligned}}                                                       \tag{1}
~~~

Thus one concave piecewise affine function gives the digit counts for each quotient. In particular, if $G$ minimizes at $\ln L$, then for any $M\ge L$,

~~~math
           \ln\frac{|\pi(MA)|}{|\pi(LA)|}
                     \le g\ln(M/L)+O(E Q_A).                         \tag{2}
~~~

The proof pays the error once even when the minimizing divisor changes many times.

### Scaling the lattice before choosing its maximizing span

Use $R=\mathbb Z[T]/F$, the map $\rho:R\to O$ given by $T\mapsto\alpha$, and the lattices $I=\ker\rho$, $J=\rho^{-1}(\mathfrak a)$. Use the [Lewis metrics and estimates (3)–(5)](all-ideals-at-a-single-slow-binary-word.md#two-lattice-costs-in-one-metric) there for widths $m\le w\le m+f$. In power coordinates let $B_w^{-1}$ be the metric matrix and $D_w=\tfrac12\ln\det B_w$. For a sublattice $H$ of $R$ put

~~~math
       M_w(H,L)=\max_{K\subseteq H}
                  \{\mathop{\mathrm{rank}}(K)\ln L-\ln\det_w K\},
~~~

including the zero lattice. This is the maximum of minus log covolume when lengths are divided by $L$. The cited estimates give

~~~math
 \begin{aligned}
       f&\ll Q_A/V,\qquad 0\le D_w-D_m\ll E Q_A,
       \\ S&\ge D_m-M_m(I,1)-O(E Q_A).
 \end{aligned}                                                       \tag{3}
~~~

Both the identity and multiplication by $T$ contract between successive metrics. A coefficient vector of absolute entries at most $L$ has image of norm at most $L\sqrt f$.

We first compare $\ln|\pi(LA)|$ with

~~~math
                   U_J(L)=D_m+f\ln L-M_m(J,L).
~~~

For any $L$, the maximum log size of a fiber on $LA$ is at most

~~~math
                   M_m(J,L)-M_m(I,L)+O(f).                          \tag{4}
~~~

Indeed apply the [Gaussian comparison on cosets](all-ideals-at-a-single-slow-binary-word.md#passing-from-remainders-to-distinct-readings) with lengths divided by $L$. After fixing one lift in $R$ of each distinct reading in the fiber and subtracting a common one, the differences lie in $J$, occupy distinct cosets modulo $I$, and have rescaled norms at most $\sqrt f$. For a fixed sufficiently small Gaussian width, the log mass of each of the two lattices equals its rescaled maximum up to $O(f)$. Pairing opposite vectors shows that the mass of each of these cosets is at least $e^{-O(f)}$ times that of $I$. This proves (4) without a factor of $\ln L$ in the error. At $L=1$, (3) and (4) give $\ln|\pi A|\ge U_J(1)-O(E Q_A)$.

### Passing from the binary count to all larger alphabets

Write $Z=Z_F$ and use ordinary power-coordinate volume on the quotient of $R\otimes\mathbb R$ by the discrete group $J$, measured on a fundamental domain. For any real $b\ge1$,

~~~math
           \ln\mathop{\mathrm{vol}}(bZ\bmod J)=U_J(b)+O(f).            \tag{5}
~~~

Indeed $`\ln\mathop{\mathrm{vol}} Z=D_m+O(f)`$. The multiplicity of $bZ$ over a coset is at most $\exp(M_m(J,b)+O(f))$ by the Gaussian bound after subtracting one point and dividing lengths by $b$. This proves the lower estimate. For the upper estimate first reduce only by a maximizing $K\subseteq J$. In the metric divided by $b$, the volume in the directions of $K$ is at most its covolume $\exp(-M_m(J,b))$. The orthogonal projection on the remaining directions lies in a ball of radius $\sqrt f$ of volume at most $\exp(O(f))$ in every dimension at most $f$. Returning to power coordinates multiplies by $\exp(D_m)b^f$. Further reduction by $J$ cannot increase the measure.

Adding half-open unit cells at distinct readings modulo $J$ gives disjoint cells on the quotient since $J\subseteq R$. The first $f$ columns give an integral basis, so up to translation these cells lie in $(L+1)Z\bmod J$. Hence $\ln|\pi(LA)|\le U_J(L)+O(f)$ by (5), since replacing $L$ by $L+1$ increases $U_J$ by at most $f\ln 2$.

For the reverse bound suppose $L\ge2$. Choose a maximal family of disjoint translates $t+\pi A$ with $t\in\pi((L-1)A)$, and let $N$ be its size. Every possible center lies in a selected translate of $\pi(A-A)$. Rounding the coefficients in $[0,L-1]^m$ to integers leaves errors in $[-1/2,1/2]^m$. Thus a translate of $(L-1)Z\bmod J$ is covered by $N$ translates of $3Z\bmod J$, since $A-A$ lifts into $2Z$. By (5),

~~~math
   \begin{aligned}
       \ln N&\ge U_J(L-1)-U_J(3)-O(f)
                         \ge U_J(L)-U_J(1)-O(f),
       \\ \ln|\pi(LA)|&\ge \ln N+\ln|\pi A|\ge U_J(L)-O(E Q_A).
   \end{aligned}
~~~

Here $U_J$ increases by between zero and $f\ln(b/a)$ on going from $a$ to $b\ge a$, directly from its definition.

### Evaluating the maximum

We show $U_J(L)\ge\Phi_{\mathfrak a}(\ln L)-O(E Q_A)$. At each width choose a maximizing lattice for $M_w(J,L)$ of greatest rank. The [two-contraction argument](all-ideals-at-a-single-slow-binary-word.md#the-contribution-of-an-invariant-subspace) applies unchanged when all lengths are divided by the same $L$. It places the images under both contractions inside the next maximizer. Hence at some width through $m+f$ the maximizing span is invariant, by rank increase until invariance. At that width the maximizer is $K=GR\cap J$ for a monic $G\mid F$ and

~~~math
        \mathop{\mathrm{rank}} K=f-g,\qquad
        [GR:K]=|\pi(G(\alpha))\,\pi(O)|.
~~~

Indeed invariant rational subspaces are ideals over the rationals. Monic division gives the integral intersection $GR$, and the optimizer is primitive in $J$.

Let $\sigma$ denote the remainder map from $F$ to $G$. Taking the quotient metric as in the cited argument gives

~~~math
       -\ln\det_w(GR)=D_w-\tfrac12\ln\det(\sigma B_w\sigma^{\mathsf T}).
~~~

The second term subtracted here is at least $v_G-O(f)$, since $Z_G$ lies in the image of the radius-$`\sqrt f`$ ball in this metric. Use the zero-dimensional convention when $G=1$. By contraction $M_m(J,L)\le M_w(J,L)$. Substitution and (3) give the claimed lower bound.

Conversely, for each $G$ the number of possible remainders of the digit sums modulo $G$ is at most $(L+1)^g e^{v_G}$ by adding integral unit cells. Each remainder gives at most $`|\pi(G(\alpha))\,\pi(O)|`$ output values. Taking the minimum proves the first line of (1) and also $U_J(L)=\Phi_{\mathfrak a}(\ln L)+O(E Q_A)$. Now (4) and averaging give the second line.

## A finite congruence test for products

Use the [original prime width sequence](how-often-a-product-fits-in-a-longer-word-at-the-original-prime-width.md#the-test-in-the-prime-field) under failure of uniform growth. Take any of its minimizing pairs $(p,x)$ and a minimizing lift $\alpha$ as there. Write $B$ for the binary set of length $n$, $C=B+x^n\cdot B$, $S=\ln|B|$, $Q=2S-\ln|C|$, $T=\ln(n/S)$ and $E=\ln(2+T)/(1+T)$. These sets are in the prime field. Use $F$ and $v_G$ above at **width $m=2n$** for the native lift.

For every integer $1\le b\le n^2$, choose $G_b$ minimizing $v_G+(\deg G)\ln b$ over monic divisors of $F$ with $G(x)=0$ in the prime field. Then

~~~math
             \ln|bC|=v_{G_b}+(\deg G_b)\ln b+O(E Q),
                 \qquad f\ll Q/T.                                  \tag{6}
~~~

Indeed the [next loss estimate (4)](how-often-a-product-fits-in-a-longer-word-at-the-original-prime-width.md#using-the-actual-bit-length) gives $Q_A\ll Q$ and the native rate at $2n$ is between $S/(2n)$ and $S/n$. The log size of $bC$ is $o(n)$ uniformly in this range. To see this, for the minimal polynomial of degree $d$ write $h$ for its log measure. The linked lift satisfies $d\ln n=o(n)$ and $h\le S/n=o(1)$. Scaling each conjugate coordinate at $z$ by $\max(1,|z|)^{-2n}$ places the native readings in a box of radius $2nb$. Distinct readings have distance at least $e^{-2nh/d}$ in the maximum of the real or complex moduli, by the nonzero integral norm. Packing gives the upper bound $2nh+O(d\ln(2nb))=o(n)$. Hence the field size term cannot minimize in (1).

Let $a,b$ now be independent uniform elements of $B$. For positive integers $r,L$ with $rL\le n^2$ define

~~~math
     \Pi_r(L)=\max_{u,v\in B,\ z\in\mathbb F_p}
          \Pr\{(a-u)(b-v)\in z+r\cdot(LC)\}.
~~~

This is at most the unrestricted $\Pi(L)$ of the prime width test. For a divisor $G$ vanishing at $x$ define $P_{G,r}$ as follows. Fix $u,v\in B$ and one residue $\xi\in(\mathbb Z/r\mathbb Z)[T]/G$. Count a pair $a,b$ if there are signed polynomials $U,V$ of degree below $n$, with coefficients in $`\{-1,0,1\}`$, such that

~~~math
        U(x)=a-u,\qquad V(x)=b-v,\qquad UV=\xi\pmod{r,G}.
~~~

Maximize its probability over $u,v,\xi$. The signed representatives may vary from pair to pair, and a pair is counted only once.

**Theorem 2.** Write $g_b=\deg G_b$ and

~~~math
      H(g)=g\ln\left(1+\frac{n}{rL\sqrt g}\right).
~~~

Uniformly over the indicated parameters,

~~~math
  \boxed{\begin{aligned}
     \ln P_{G_L,r}-O(EQ+H(g_L)) &\le \ln\Pi_r(L)
          \\ &\le \ln P_{G_{rL},r}+O(EQ+H(g_{rL})).
  \end{aligned}}                                                      \tag{7}
~~~

In particular, when $rL\ge n/\sqrt{g_L}$ the first error is $o(Q)$. If the same polynomial minimizes at both ends, the two log probabilities then agree up to $o(Q)$. Taking $r=\lceil n/L\rceil$ for $1\le L\le n$ works without any degree condition, using only the elementary digit bound for convolution.

### Counting inside one residue class

Put $R_G=\mathbb Z[T]/G$. In $R_G$ let $D_G$ be the signed set of length $n$, and $C_G$ the binary set of length $2n$. For $b=rL$ or $2rL$ we use

~~~math
              \ln|D_G D_G+bC_G|
                  \le v_G+g\ln(rL)+O(g+H(g)).                        \tag{8}
~~~

This follows before the final reduction at $x$ in the [product covering in the remainder space](combinatorial-coverings-for-products-of-binary-sums.md#covering-products-in-the-remainder-space). Here $D_G D_G$ denotes products and $bC_G$ denotes additive sums. For $rL\ge n$ the elementary proof suffices. Ordinary convolution has coefficient magnitudes at most $n$. All the outputs, after adding unit cells, lie up to translation in $(2n+b+1)Z_G$.

Take $G=G_L$ and fix maximizing $u,v,\xi$ for $P_{G,r}$. For each successful pair choose one product $w=UV$ in $R_G$. Choose one lift $c\in LC_G$ of each element of $LC$, possible since $G(x)=0$. As the pairs and lifts vary, all values $w-rc$ are in a single coset of $rR_G$. Call their set $Y$.

Adding the $r^g$ representatives with digits below $r$ on the first $g$ powers to $Y$ gives distinct sums, since reduction modulo $r$ recovers the representative. Also $-LC_G$ is a translate of $LC_G$ by complementation, and all the sums lie in a translate of $D_GD_G+(rL+r)C_G$. Thus (8) gives

~~~math
        \ln |Y| \le v_G+g\ln L+O(g+H(g))
                       \le \ln|LC|+O(EQ+H(g)).
~~~

In the last step use (6). Each successful pair supplies exactly $|LC|$ values of $Y$, since multiplication by $r$ is injective on the free abelian group $R_G$. Some single value accounts for a fraction at least $|LC|/|Y|$ of the successful pairs. Evaluating that value at $x$ gives one permitted translate for $\Pi_r(L)$, proving the lower bound.

### Returning from one translate to congruences

Now take $G=G_{rL}$, and maximizing $u,v,z$ for $\Pi_r(L)$. For each successful pair choose signed lifts of the differences by subtracting binary words, with product $w\in D_GD_G$, and a lift $c\in LC_G$ of a witnessing target. All values $y=w-rc$ evaluate to $z$ at $x$. Call this set $Y'$.

Add to $Y'$ one lift in $(rL)C_G$ of each value of $(rL)C$. The resulting $`|Y'|\,|(rL)C|`$ sums are distinct because evaluation recovers the chosen lift. They belong to a translate of $D_GD_G+(2rL)C_G$. Therefore (8) and (6) at $rL$ give

~~~math
                   \ln|Y'|\le O(EQ+H(g)).
~~~

One $y$ accounts for at least the reciprocal fraction of successful pairs. Their products all give the residue of $y$ modulo $rR_G$. This proves the other side of (7).

### What a lower bound still needs

For example, at $L=\lfloor\exp(\sqrt T)\rfloor$ and $r=\lceil n/L\rceil$, the [prime width upper bound (1)](how-often-a-product-fits-in-a-longer-word-at-the-original-prime-width.md#the-test-in-the-prime-field) and (7) force

~~~math
                  \ln P_{G_L,r}\le -(1/2-o(1))Q .
~~~

The same holds for every smaller modulus with $rL\ge n/\sqrt{g_L}$. Thus it suffices to defeat this estimate by a fixed positive fraction of $Q$ on the selected widths. By averaging over residues and also taking $a=u$ we always have $\ln P_{G_L,r}\ge-\min(g_L\ln r,S)$. For instance (7) gives

~~~math
        \ln\Pi(L)\ge -\min\left\{S,g_L\ln\left\lceil\frac{n}{L\sqrt{g_L}}\right\rceil\right\}
                       -O(EQ)\qquad(1\le L\le n).
~~~

### The cost of averaging over residues

At $\ln L=o(T)$ and $rL\ge n/\sqrt{g_L}$, an estimate just using the number of residues falls short by at least a factor of two in the exponent. More precisely, fix any $u,v\in B$. Choose signed representatives for the two differences for **each input pair**, in any manner, and let $p_\xi$ be the resulting distribution of their product residues for $G=G_L$. Then

~~~math
      \boxed{\displaystyle
        \sum_\xi p_\xi^2\le \exp(-Q+o(Q)),\qquad
        g_L\ln r\ge Q-o(Q).}                                         \tag{9}
~~~

Indeed within each class $\xi$ there are at most $\exp(2S-Q+o(Q))$ distinct products in the prime field. For this use the argument with $Y$ above, taking zero for the target. It bounds the number by $|LC|\exp(O(EQ+H(g_L)))$. Here $\ln|LC|\le2S-Q+O(EQ+f\ln L)$ by (2) at width $2n$ from alphabet one, which gives the claim. Let $N_\xi(t)$ count the pairs assigned to $\xi$ with actual prime field product $t$. Applying Cauchy–Schwarz within each residue and then the [translated product energy bound (1)](products-of-two-ordinary-binary-sums-at-every-prime.md#the-quantitative-estimates) gives

~~~math
   e^{4S}\sum_\xi p_\xi^2
       \le \exp(2S-Q+o(Q))\sum_t\left(\sum_\xi N_\xi(t)\right)^2
       \le \exp(4S-Q+o(Q)).
~~~

The hypotheses and errors of the energy bound are checked in the [prime width proof](how-often-a-product-fits-in-a-longer-word-at-the-original-prime-width.md#from-cardinalities-to-the-probability), including product zero. The second inequality of (9) follows by Cauchy–Schwarz on $r^{g_L}$ residues. Taking $r=\lceil n/(L\sqrt{g_L})\rceil$ yields $g_L\ge (2-o(1))Q/\ln n$. Indeed $g_L=o(Q)$ and $g_L\gg Q/\ln n$, so $\ln g_L=\ln n-O(\ln j)$ by the lower bound on $Q$ in that proof.

Thus the modulus test requires more than a count of available residues. The lower bound for a single unusually large class needed to contradict (9) remains open.
