# The determinant at the onset of many signed ratios

The [first ratio test](the-first-signed-ratio-equal-to-the-width.md) uses one nonzero equality between two signed sums. Here we locate the transition to **many distinct values** realizing a ratio of polynomial height. The shift determinant contributes to the answer at leading order. We also allow an arbitrary fixed number of integer multiples of the same value, with no dependence on their factorization.

## Statement

Let $\alpha$ run through nontorsion algebraic units of degree $d$ with $h=\ln M(\alpha)\to0$, such that no quotient of distinct conjugates is a root of unity. Let $P$ be the minimal polynomial, $O=\mathbb Z[\alpha]$, and put

~~~math
          L=d\ln d,\qquad
          g=\min\{\ln M(\beta):\ \beta\text{ a nontorsion algebraic unit},
                                    \ \deg\beta\le\lceil L\rceil\}.
~~~

Then $d\to\infty$ by finiteness at bounded degree and measure. For any monic integer polynomial $B$ let $E_B(b)$ be the log Euclidean covolume of its first $b$ coefficient shifts minus $b\ln M(B)$. Use integer widths $b$ with $b/L\to\infty$ and $b\le d(\ln d)^C$ for fixed $C$. Write

~~~math
      A_b=\left\{\sum_{i=0}^{b-1}a_i\alpha^i:a_i\in\{0,1\}\right\},
      \quad D_b=A_b-A_b,\quad S_b=\ln|A_b|,\quad
      T_b=bh+E_P(b),\quad R_b=(E_P(b)-bg)_+ .
~~~

**Theorem 1.** Uniformly in this range,

~~~math
 \boxed{\displaystyle
           T_b-R_b-o(L)\le S_b\le T_b+o(L),\qquad
                      0\le E_P(b)\le (1/2+o(1))L .}                   \tag{1}
~~~

Take nonzero integers $m_1,\ldots,m_k$ of joint gcd one, for fixed $k$. Put $M=\max_i|m_i|$ and define

~~~math
          C_b(\mathbf m)=\{z\in O:m_i z\in D_b\text{ for every }i\}.
~~~

Then, with $W_b=(T_b-d\ln M)_+$,

~~~math
 \boxed{\displaystyle
          W_b-kR_b-o_k(L)\le \ln |C_b(\mathbf m)|
                              \le W_b+o_k(L).}                        \tag{2}
~~~

Only the maximum absolute coefficient enters the main term. For two relatively prime coefficients this counts the distinct values in $m_1D_b\cap m_2D_b$, by Bézout's identity. The same conclusion holds with a single prescribed ideal of log index $a$ imposed on $z$, replacing $W_b$ by $(T_b-d\ln M-a)_+$. All estimates include the zero solution.

For example, if $bg\ge L/2$ the errors in (1) and (2) are $o_k(L)$. With $M=d$ the transition is at $bh=L-E_P(b)$ to this precision. The error bound does not distinguish one nonzero solution from zero when the main term vanishes.

### A sharp comparison between two polynomial heights

Suppose $g/h\to1$. Let $B_m$ be the first width where $|D_b\cap mD_b|\ge d^{d/4}$. Set $e_d=E_P(\lceil L/h\rceil)/L$. For $m=d,d^2$ we have

~~~math
 \boxed{\begin{aligned}
             hB_d/L&=5/4-e_d+o(1),
             \\ hB_{d^2}/L&=9/4-e_d+o(1),
             \\ h(B_{d^2}-B_d)/L&=1+o(1).
 \end{aligned}}                                                       \tag{3}
~~~

Thus the difference of two observed widths cancels the entire determinant contribution. The comparison is at polynomial heights, where a bound with an additive error $O(d\ln b)$ in the log count would leave the transition unresolved.

Indeed $0\le e_d\le 1/2+o(1)$ by (1). On any fixed compact range of $bh/L$ in $(1/2,\infty)$ we have $R_b=o(L)$ and $E_P(b)=e_d L+o(L)$ by the width comparison below. The [degree lower bound (8)](../2026-12-18/an-early-return-in-one-pair-of-ordinary-binary-words.md#two-rates-with-different-degree-cutoffs) on the log measure ensures these widths are at most $d(\ln d)^5$ eventually. Bracket each proposed crossing by subtracting and adding a small fixed positive constant to $bh/L$. Apply (2), then monotonicity in $b$ and let the constant decrease to zero.

## The two volume bounds

Let $V_w$ consist of the first $w$ powers in the integral power basis of $O$, and put

~~~math
       G_w=V_w V_w^{\mathsf T},\qquad J_w=\tfrac12\ln\det G_w .
~~~

For $w\ge d$ the kernel of $V_w$ has integral basis the first $w-d$ shifts of $P$. Thus by complementary minors, or completing those shifts with the first $d$ coordinate vectors,

~~~math
            J_w=(w-d)h+E_P(w-d),\qquad
            J_w\le (w-1)h+\tfrac d2\ln w .
~~~

The inequality follows by applying Hadamard to the matrix of the conjugate powers and using the nonzero integral discriminant. Taking $w=b+d$ gives the bound on $E_P(b)$ in (1), since the excess is nonnegative by orthogonalization and Jensen. By the [angular width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error), changing $b$ by a bounded factor bounded away from zero changes $E_P(b)$ by $o(L)$. Indeed the cost is $O(d+(E_P(b)+d)/\ln(b/d))$. In particular

~~~math
                        J_b=T_b+o(L),\qquad J_{b+d}=T_b .
~~~

The ellipsoid of squared norm $v^{\mathsf T}G_b^{-1}v$ and radius $\sqrt b$ contains $A_b$ and $D_b$ by least squares. It also contains the standard unit cell, by the first $d$ columns. The log number of order elements in any fixed dilation of this ellipsoid is at most

~~~math
                  J_b+O(d(1+\ln(b/d)))=T_b+o(L) .                     \tag{4}
~~~

This follows by adding unit cells and using the volume of a Euclidean ball. It proves the support upper bound.

### Every fixed list of multiples

Write $\mathfrak a$ for the imposed ideal, with $O$ allowed. Count elements of this lattice in the same ellipsoid with radius $\sqrt b/M$. Its log count is

~~~math
                         (T_b-d\ln M-a)_++o(L).                       \tag{5}
~~~

For the upper bound use the [varying norm rank estimate (3)](a-determinant-price-for-signed-representations-at-every-start.md#a-rank-estimate-for-varying-norms) for the squared norms with matrices $G_{b+i}^{-1}$ for $0\le i\le d$. The identity and multiplication by $\alpha$ both contract between successive norms, since the columns at the next width contain both lists. The final negative log covolume is $J_{b+d}$ for $O$. The additional cost $(d/2)\ln(b/d)+O(d)$ is $o(L)$. For the lower bound translate a ball of half the radius in the initial metric and subtract one of its points from the others. The average number in a translate is the volume divided by the covolume, giving the claimed lower bound by $J_b=T_b+o(L)$ and the zero solution.

Every solution in (2) lies in this small ball by the largest multiple. Conversely let $Z$ be all lattice points there. Map

~~~math
           (z,v_1,\ldots,v_k)\longmapsto(m_i z+v_i)_{i=1}^k,
                         \qquad z\in Z,\quad v_i\in A_b .
~~~

Every output coordinate lies in the doubled ellipsoid. Thus by (4) some fiber has log size at least $\ln|Z|+k(S_b-T_b)-o_k(L)$. All its $z$ values are distinct. Subtracting a fixed one yields distinct solutions respecting the ideal. This proves (2) subject to the lower bound of (1).

### Several linear constraints on the same signed readings

The volume argument yields an extension to **every** homogeneous system with integer coefficients. Let $\Lambda\subseteq\mathbb Z^k$ be any subgroup of rank $r$. Take tuples $y\in D_b^k$ and require that their vector of coefficients at each of the $d$ positions in the power basis belong to $\Lambda$. Denote the number by $N_\Lambda$. Taking $\Lambda$ to be the integer solution lattice of a matrix equation imposes that equation on the readings in $O$. A finite index subgroup can also impose congruences in the order.

Write $\lambda_i$ for the least Euclidean radius containing $i$ independent lattice vectors of $\Lambda$. For fixed $k$, uniformly in the subgroup, put

~~~math
                W_\Lambda=\sum_{i=1}^r (T_b-d\ln\lambda_i)_+ .
~~~

Then

~~~math
       W_\Lambda-kR_b-o_k(L)\le\ln N_\Lambda
                                 \le W_\Lambda+o_k(L).                \tag{5a}
~~~

For example, split an integer $m$ into pairwise coprime factors $m_1,\ldots,m_r>1$ and require $y_i\in m_iO$ independently. The individual thresholds survive even when the product of the indices exceeds the size of the entire box. For the rank-one subgroup generated by a prescribed list of multipliers, the single minimum differs from its maximum absolute entry by at most a factor $\sqrt k$.

Here is a proof with the constants independent of the relative sizes of the minima. Choose each $w_i$ shortest in $\Lambda$ outside the real span of the preceding choices, so $`\|w_i\|=\lambda_i`$. In an orthonormal frame adapted to their successive spans divide axis $i$ by $\lambda_i$. The transformed lattice has minimum length at least one. Indeed a vector whose last nonzero coordinate is $i$ had length at least $\lambda_i$ before rescaling. Disjoint balls of radius $1/2$ show that the transformed covolume is bounded below by a positive constant depending only on $k$. Thus

~~~math
       \det\Lambda\gg_k\prod_i\lambda_i,\qquad
           [\Lambda:\textstyle\sum_i\mathbb Z w_i]\ll_k 1 .
~~~

The second inequality uses Hadamard. The columns $w_i/\lambda_i$ have Gram determinant bounded below by a positive constant depending only on $k$, and norm one. Thus their dual vectors in the span have norm $O_k(1)$ by the cofactor formula.

Write an admissible tuple as $\sum_i w_i z_i$. Multiplying the $z_i$ by the bounded index puts them in $O$. By the dual vector bound their resulting norms for $G_b^{-1}$ are $O_k(\sqrt b/\lambda_i)$. Applying the count (5) with these radii gives the upper bound, since a bounded change of radius costs $O_k(d)$. Conversely, take independent $z_i$ in $O$ with radii $\sqrt b/(k\lambda_i)$. The resulting tuples are distinct and have each coordinate in the original ellipsoid. Add a freely chosen tuple of $A_b^k$ to each, then subtract a fixed tuple of inputs in a largest fiber as in (2). This gives the lower bound. The zero subgroup is immediate.

For a system with an arbitrary integer matrix this gives a formula involving only the lengths of independent solutions in the coefficient lattice. The [general image and fiber bound](linear-equations-on-several-binary-words.md#a-lattice-calculation) also permits different words, with a separate lattice in the lifted coordinates.

## Why the native determinant is attained

The support upper bound gives $S_b/b\le h+O(L/b)=o(1)$. Form the [full polynomial](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) at threshold $\ln\sqrt2$ for the word of width $b$. Denote it by $F$, its degree by $f$, its log measure by $H$ and put $X=S_b-bH$. The polynomial is monic with unit constant term and divisible by $P$. By (3) of that proof,

~~~math
       0\lt X\le S_b-bh=O(L),\quad f=o(L),\qquad E_F(b)=O(L).
~~~

Moreover

~~~math
                         S_b\ge bH+E_F(b)-o(L).                        \tag{6}
~~~

Indeed in its projected volume formula (4) the shift determinant contributes $(b-f)H+E_F(b-f)$. The log projected volume is at least $-O(D)$ by the [central body in the quotient](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#doubling-the-width), where the codimension $D$ satisfies $D\ln(b/S_b)\ll X$. The width comparison changes $E_F(b-f)$ to $E_F(b)$ at cost $o(L)$.

If $F/P$ contains any nontorsion factor, even another copy of $P$, its log measure is at least $g$ since $f\le\lceil L\rceil$. Then $S_b\ge b(h+g)$ already gives (1). It remains to consider $F=P C$ with $C$ cyclotomic, allowing products and multiplicities. We will show $E_F(b)\ge E_P(b)-o(L)$. This step needs no minimality of the binary count.

### The cyclotomic part cannot cancel the leading term

We spell out the adaptation of the [cyclotomic correlation argument (10)–(13)](the-size-of-a-power-fiber-at-arbitrary-exponents.md#a-scalar-product-for-the-excess). Use $b$ for its width and $L$ for its error scale. The [signed combination estimate (6)](one-representative-per-power-fiber-at-a-binary-minimum.md#averaging-the-cost-over-rotations) applied to $C=F/P$ gives $E_C(b)=O(L)$.

For any fixed list of monic integral polynomials $A$ with degree $o(L)$, bounded log measure and $E_A(b)=O(L)$, let $v_A$ be the optimizing density in the cited argument, with constants factored out and the real logarithmic energy inner product. Its rules give

~~~math
 \begin{aligned}
    \|v_A\|^2&=2E_A(b)+o(L),\qquad
           v_{AB}=v_A+v_B+o(\sqrt L),
    \\ \langle v_A,v_B\rangle&\le o(L)\qquad(\gcd(A,B)=1).
 \end{aligned}
~~~

They also give the adjoint rules for powering the roots, denoted by $A^{[p]}$ with multiplicities, and substituting $T^p$. The error is $o(L)$ in pairings. These rules apply because $b/\deg A\to\infty$ and $(E_A(b)+\deg A)/\ln(b/\deg A)=o(L)$ for each nonconstant entry. The coprime inequality uses only integrality of the nonzero resultant. Constants give the zero vector.

For each fixed odd prime $p$, $P_p=P^{[p]}$ is irreducible of degree $d$ by the hypothesis on conjugates. Distinct primes give coprime polynomials since their log measures are $ph$. Crucially, the same embedding bound used for $P$ gives

~~~math
        E_{P_p}(b)\le \tfrac d2\ln(b+d)+(d-1)ph
                              \le (1/2+o_p(1))L .
~~~

The limiting norm bound is independent of the fixed prime. This replaces the power estimates at a binary minimum.

Write $C=\prod_m\Phi_m^{a_m}$, let $C_0$ retain just the orders prime to $p$, and set $K_1=\prod_m\Phi_m^{a_{pm}}$, with $K_{1,0}$ its part of orders prime to $p$. By the [splitting argument (13)](the-size-of-a-power-fiber-at-arbitrary-exponents.md#splitting-a-cyclotomic-product-at-one-prime),

~~~math
             E_{K_1}(b)\ll L/p,\qquad
               E_{C_0}(b)+E_{K_{1,0}}(b)\ll_p L .
~~~

Indeed that step uses only $\deg C=o(L)$, $E_C(b)=O(L)$, and $b/\deg C\to\infty$ when $C\ne1$. Its interleaving at $p^j$ gives at least $p^j-2p^{j-1}$ copies of the polynomial with multiplicities $a_{p^jm}$. The total excess is at most $E_C(2p^j b)$, so the width comparison gives the absolute constant in the first estimate for fixed $p$ and large $d$. The signed combination estimate there gives the other two bounds and covers the quotients below.

From $C K_{1,0}=C_0 K_1(T^p)$, the adjoint rules and coprimality,

~~~math
 \begin{aligned}
     \langle v_P,v_{C/C_0}\rangle
          &=\langle v_{P_p},v_{K_1}\rangle-
                   \langle v_P,v_{K_{1,0}}\rangle+o_p(L)
                         \ge -O(L/\sqrt p)-o_p(L),
     \\ \langle v_{P_p},v_C\rangle
          &\le\langle v_{P_p},v_{C_0}\rangle+o_p(L)
            =\langle v_P,v_{C_0(T^p)}\rangle+o_p(L)
                         \le\langle v_P,v_{C_0}\rangle+o_p(L).
 \end{aligned}
~~~

Here $C_0$ divides $C_0(T^p)$ and all its factors are cyclotomic. In particular if $\langle v_P,v_C\rangle\le-\epsilon L$ along a sequence, the same upper bound with $\epsilon/2$ holds for $P_p$ in place of $P$ at each of any fixed number $r$ of sufficiently large fixed primes, eventually. But the sum of those $v_{P_p}$ has squared norm at most $(r+o_r(1))L$ by pairwise coprimality. Pairing it with $v_C$ contradicts Cauchy–Schwarz for sufficiently large fixed $r$. Thus the cross term is $o(L)$, proving the required estimate and (1).

## Why the regime in (3) suffices

If uniform exponential growth fails, there are units as in (3) with $h$ arbitrarily small. In fact let $a_j$ be the least log measure at degree at most $2^j$ among nontorsion algebraic units. Choose an attaining unit of **least degree** $d$. Its conjugates have no torsion ratios, since otherwise [the product in a torsion class](disjoint-powers-and-a-joint-count-at-all-the-retained-widths.md#every-power-preserves-degree) gives a lower degree at the same measure. Under failure we have $a_j\to0$ and $a_j\gg j^{-3}$. Thus

~~~math
         \sum_{j_0\le j\le J}
            \ln\frac{a_j}{a_{j+\lceil 2\log_2 j\rceil}}
                                    =O((\ln J)^2).
~~~

Indeed each nonnegative adjacent log decrease occurs at most $O(\ln J)$ times and their sum through $2J$ is $O(\ln J)$. Since $d\le 2^j$, the denominator is at most $g\le h=a_j$ eventually. Taking indices outside the set where the displayed summand exceeds $j^{-1/2}$ gives $g/h\to1$, and the excluded set through $J$ has size $O(\sqrt J(\ln J)^2)$.

In particular it would suffice to prove $B_{d^2}-B_d=O(d\ln d)$ for these least-degree choices whenever $h$ is sufficiently small and $g/h\ge 9/10$, with the two counts attained. The needed bound on this difference remains open.

The statements use ordinary signed sums and can be read in a prime field. For instance at a reducing root modulo a prime with $d^2$ bits, the binary partition and the two ratio counts through width $d(\ln d)^5$ agree exactly for large $d$. Every nonzero difference tested has log absolute norm $O(d\ln d+d(\ln d)^5 h)=o(d^2)$, excluding a spurious congruence. Existence of such primes with a reducing root of order at least $d^2$ follows from the [reducing-prime estimate](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence).
