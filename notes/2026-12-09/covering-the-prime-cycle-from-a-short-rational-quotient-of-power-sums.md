# Covering the prime cycle from a short rational quotient of power sums

Put \(Q=\ln p\), \(n=\lceil\log_2 p\rceil\), and let \(K S_j(y)\) be the residues represented by digits \(0,\ldots,K\) on \(1,y,\ldots,y^{j-1}\), with \(y\in\mathbb F_p^\times\). The following bounds are unconditional at every sufficiently large prime. No order restriction on \(y\) is needed.

Suppose \(1\le s\le n\) and \(y^s=a/b\bmod p\), where \(a,b\) are nonzero coprime integers, \(p\nmid ab\), \(|a|\ne|b|\), and \(M=\max(|a|,|b|)\). For an absolute \(C\),
\[
       K\ge C\sqrt{\ln(2n)},\qquad  M\le K/10
       \quad\Longrightarrow\quad K S_{n+s}(y)=\mathbb F_p .             \tag{1}
\]
Thus the half-target is reached within the same \(n+s\) original positions. For \(s=o(n)\) the leading constant one in units of \(n\) is optimal even for the half-target when \(\ln K=o(n)\). At \(y=2\) the largest nonnegative integer represented at width \(j\) is \(K(2^j-1)\), while the least nonnegative residue of \(2^{-1}\) is \((p+1)/2\). This requires \(j\ge n-O(\ln(2K))\). If an order cutoff \((\ln p)^2\) is imposed, it discards only polynomially many dyadic primes in \(n\) for this example, by the nonzero product of \(2^i-1\) over \(i\le(n\ln2)^2\).

## A common factor for every short relation at a missed residue

There is an absolute \(C_0\) with the following property. For \(B\ge1\), if
\[
          K\ge C_0B\sqrt{\ln(2n)}\quad\text{and}\quad
                    K S_n(y)\ne\mathbb F_p ,
\]
then one monic irreducible unit polynomial \(P\), with \(P(y)=0\bmod p\) and \(0\le\ln M(P)<\ln2\), divides **every** integral \(G\) with
\[
              G(y)=0\bmod p,\qquad \deg G\le n,\qquad \|G\|_1\le B.    \tag{2}
\]
For instance, if any number of signed returns on these \(n+1\) positions, each of weight at most \(B\), have constant common gcd, then \(K S_n(y)=\mathbb F_p\). The conclusion concerns the first \(n\) digit positions. The auxiliary returns can include the next position.

Use the finite cube inverse at \(w=6+\ln B\), \(b_0=\lfloor Q/w\rfloor\), and \(J=n\). Its hypotheses are \(J\ge4b_0+6\) and \(K\ge 6e^w\sqrt{\ln(2J)}\). The former holds for sufficiently large \(p\). If \(K\ge p-1\) coverage already follows at site zero. Otherwise the assumed digit bound ensures \(w<Q\) at large \(p\). A missed residue gives a primitive integral \(D\), \(D(y)=0\bmod p\), and \(1\le\deg D\le c\le b_0\) such that
\[
             (n-2c-1)\ln M(D)+wc\le Q .
\]
Because \(n\ln2\ge Q\) and \(wc>(2c+1)\ln2\), we have \(H_D=\ln M(D)<\ln2\). Both nonzero endpoints of \(D\) have magnitude one. Choose a monic irreducible factor \(P\) vanishing at \(y\bmod p\). It has unit constant term, \(d=\deg P\le c\), and \(H_P\le H_D\). If \(P\nmid G\) for any \(G\) from (2), its resultant with \(G\) is a nonzero multiple of \(p\) and
\[
        Q\le\ln|\operatorname{Res}(P,G)|\le n H_P+d\ln B.
\]
But \((n-2c-1)H_D+wc> nH_P+d\ln B\), since \(c(w-\ln B)=6c>(2c+1)\ln2\). This contradicts the inverse inequality. The same factor works for all \(G\). [Finite inverse and its cube constant](the-digit-alphabet-needed-to-cover-every-multiplier-above-an-order-cutoff.md#a-cube-covering-bound-in-the-finite-inverse)

## Using one rational value on the original digits

More generally let \(U,V\) be integer Laurent polynomials, with their joint support in an interval of exponent diameter \(s\le n\). Write \(L=\|U\|_1+\|V\|_1\), and suppose \(V(y)\ne0\) and \(U(y)/V(y)=a/b\bmod p\) for a primitive nonzero fraction as above, now allowing \(|a|=|b|\). Shift both filters by the same monomial so that their exponents lie in \([0,s]\). Suppose \(G=bU-aV\) is nonzero and has no monic irreducible factor with constant term a unit. Then
\[
 K\ge C_1 L^2\sqrt{\ln(2n)},\qquad M\le K/(5L)
       \quad\Longrightarrow\quad K S_{n+s}(y)=\mathbb F_p              \tag{3}
\]
for an absolute \(C_1\). A sufficient arithmetic test is that \(V\) reduce to a nonzero monomial modulo some prime dividing \(b\), or \(U\) do so modulo a prime dividing \(a\). The reduction of a monic factor with unit constant term has its full positive degree and nonzero constant term, so it cannot divide a monomial. For (1) take \(U=T^s,V=1\). A unit root would have rational \(s\)-th power \(a/b\), necessarily a rational unit, excluded by \(|a|\ne|b|\). Formula (3) also permits \(y-F(y)=a/b\) for any bounded-coefficient-sum Laurent correction \(F\), when \(|b|\ge2\) and the joint span of \(1,T-F(T)\) is at most \(n\).

Put \(k=\lfloor K/L\rfloor\ge4M\). For every integer \(z\) with
\[
          \left|z-\tfrac12k(a+b)\right|
                  \le \tfrac12(k-M)(|a|+|b|),
\]
choose a real solution \(a v+b u=z\) in \([M/2,k-M/2]^2\). There is also an integral solution since \((a,b)=1\). All integral solutions on that real line are spaced by the vector \((b,-a)\) in the \((v,u)\) coordinates. A nearest integral solution differs from the chosen real one by at most \(M/2\) in each coordinate and lies in \([0,k]^2\). The set of integers \(a[0,k]+b[0,k]\) therefore contains a translate of \(\{0,\ldots,K'\}\) with \(K'\ge(k-M)(|a|+|b|)-1\ge kM/2\).

Independently choose a pair of digits in this smaller square at each of the \(n\) positions, and form the polynomial \(U(T)\sum v_iT^i+V(T)\sum u_iT^i\). Its coefficients at each physical position range over an interval of length at most \(kL\le K\). A single fixed translation puts all such words into the original nonnegative digit box of width \(n+s\). After multiplying their field values by \(b/V(y)\), they realize every independent choice of digits \(a v_i+b u_i\), hence a translate of \(K'S_n(y)\). In particular a failure to cover with the original digits implies a failure with cap \(K'\) at width \(n\). Taking \(C_1\) large ensures \(K'\ge C_0 LM\sqrt{\ln(2n)}\). Applying (2) at \(B=LM\) would then give a monic unit divisor of \(G\), since \(\|G\|_1\le LM\). This proves (3). The same argument permits any collection of actual relations of degree at most \(n\) and coefficient sum at most \(LM\) with no common monic unit divisor, even if \(G\) individually does have one. The ratio \(U(y)/V(y)\) is needed for this enlargement of the digit cap.

## Constructing the digits at a rational multiplier

For \(y=a/b\bmod p\) itself, the half-target and all other residues have an explicit construction. If \(M\ge2\), \(|a|\ne|b|\), and \(K\ge |a|+|b|-1\), then
\[
               K S_{1+\lceil Q/\ln M\rceil}(y)=\mathbb F_p .           \tag{4}
\]
Write \(j=1+\lceil Q/\ln M\rceil\), \(v_i=a^i b^{j-1-i}\) for \(0\le i<j\), and \(V_j=\sum |v_i|>p\). Given a target \(t\bmod p\), choose an integer \(z\equiv b^{j-1}t\bmod p\) within \(p/2\) of \(c=(K/2)\sum v_i\). The set of real vectors of digits within distance \((K+2-|a|-|b|)/2\) of \(K/2\) in each coordinate maps under \(v\) to an interval centered at \(c\). Its radius is strictly larger than \(p/2\), so there is an interior solution \(v\cdot u=z\). One explicit choice is \(u_i=K/2+(z-c)\operatorname{sign}(v_i)/V_j\).

Compute any integral solution \(v\cdot v'=z\) by Bézout on \(v_0,v_{j-1}\), which are coprime. The coefficient polynomial \(v'-u\) is a real multiple \((bT-a)C\), since it vanishes at \(a/b\) over the reals. Round the coefficients of \(C\) to nearest integers \(C_0\). The integral polynomial \(v'-(bT-a)C_0\) has degree less than \(j\) and its coefficient differences from \(u\) have magnitude at most \((|a|+|b|)/2\). Thus every integer digit is strictly between \(-1\) and \(K+1\), and the original congruence holds. In particular this algorithm produces digits for the prescribed half with no search through residue classes.

When \(b\) is odd the half-target also satisfies a matching lower bound. If a word of width \(j\) hits it, \(2\sum d_i v_i-b^{j-1}\) is odd and divisible by \(p\). Its magnitude is at most \((2K+1)M^j\), since the geometric sum \(V_j\le M^j/(M-\min(|a|,|b|))\le M^j\). Thus the first hitting width lies between \((Q-\ln(2K+1))/\ln M\) and the width in (4). At an even denominator the half can already be a native digit value, as at \(y=1/2\). The uniform covering bound for all high-order multipliers, including those without a short relation of the indicated type, still depends on the Mahler gap. [Single-target covering criterion](the-time-for-repeated-binary-subset-sums-to-cover-the-prime-cycle.md#one-prescribed-residue-suffices)


## The leading time at an irreducible rational radical

Let \(y^s=a/b\bmod p\), where \(a,b\) are coprime nonzero integers, \(p\nmid ab\), \(M=\max(|a|,|b|)>\min(|a|,|b|)=m_0\), and \(s\ge1\). Set \(K_0=|a|+|b|-1\). Write \(T_K(y)\) for the first full covering width. If \(bT^s-a\) is irreducible over the rationals, then at every prime
\[
 \frac{Q}{\ln M}-O(s)\ \le\ T_{K_0}(y)\
 \le\ \frac{Q}{\ln M}
          +\frac{s\,\ln\ln(3s)}{2\ln M}+O(s).                           \tag{5}
\]
For \(K\ge K_0+\lceil\sqrt{\ln(2s)}\rceil\), the upper bound improves to \(Q/\ln M+O(s)\). All constants are absolute, including when \(a,b,s\) vary together. For fixed \(a,b\) this gives full covering with a constant alphabet to leading order whenever \(s\ln\ln(3s)=o(Q)\). The special case of radix two already has this width with the binary alphabet. The argument below covers nonintegral rational radices such as \(2/3\), where \(3T^s-2\) is Eisenstein for every \(s\). [Earlier binary radix-two covering estimate](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-at-moving-roots-of-two-in-a-prime-cycle.md#counting-and-covering-the-digit-box)

For the upper bound we may reverse the powers, since multiplication by \(y^{j-1}\) takes the width-\(j\) support at \(y^{-1}\) onto that at \(y\). Thus take \(|a|>|b|\) and put \(\rho=(|a|/|b|)^{1/s}\). In integer coefficient coordinates of length \(s\), scale coordinate \(i\) by \(\rho^i\), \(0\le i<s\). The kernel of evaluation at \(y\) becomes a lattice \(\Lambda\) of determinant \(p\rho^{s(s-1)/2}\). Multiplication by \(T\) modulo \(bT^s-a\) in the scaled space is a similarity \(S\) of ratio \(\rho\). For every \(0\le h<s\) one has \(bS^h\Lambda\subseteq\Lambda\). Indeed in applying the cyclic shift by \(h\), any coefficient crosses the last position at most once, and its only possible denominator is \(b\). Evaluation of the resulting integral word is \(b y^h\) times the original value. Consequently \(b(S^*)^h\) preserves the dual lattice by inclusion and has operator norm at most \(M\).

Write \(\lambda\) for the least normalized determinant \((\det\Gamma)^{1/\operatorname{rank}\Gamma}\) among nonzero sublattices of \(\Lambda^*\), and take a minimizer \(\Gamma\) of rank \(k\). Existence follows from the discreteness of every exterior power. Let \(V_h\) be the span of \((S^*)^i\Gamma\) for \(0\le i\le h\), \(V_{-1}=0\), and put \(k_h=\dim V_h-\dim V_{h-1}\). The operator \(S^*\) is rational for the dual rational structure, since \(bS^*\) preserves \(\Lambda^*\) when \(s>1\), and the dimension-one case is immediate. Its irreducible characteristic polynomial over \(\mathbb Q\) is \(T^s-a/b\), so \(V_{s-1}\) is the full space. In \(\Gamma\) the kernel of projection of \((S^*)^h\Gamma\) off \(V_{h-1}\) is primitive of rank \(k-k_h\). Its determinant is at least \(\lambda^{k-k_h}\). Projecting \(\Gamma\) off the span of this kernel gives a lattice of determinant at most \(\lambda^{k_h}\), by extending a basis of the kernel. Apply \(b(S^*)^h\) to those basis extensions and project off \(V_{h-1}\). Their new \(k_h\)-dimensional volume is at most \((M\lambda)^{k_h}\), since the map kills the kernel after projection and has norm at most \(M\). Assembling the lifted vectors over \(0\le h<s\) gives \(s\) independent vectors of \(\Lambda^*\). Thus \(\det\Lambda^*\le(M\lambda)^s\).

It follows that every sublattice of \(M p^{1/s}\rho^{(s-1)/2}\Lambda^*\) has determinant at least one. The cube covering theorem for lattices with weakly stable dual now bounds the covering radius of \(\Lambda\) in maximum norm by
\[
                 C M p^{1/s}\rho^{(s-1)/2}\sqrt{\ln(2s)} .
\]
This applies the theorem to the correspondingly contracted primal lattice and uses the usual expected maximum bound on \(s\) standard Gaussian coordinates. [Letwin, Reis and Rothvoss, Theorem 1.2](https://arxiv.org/html/2610.29238v2#S1.Thm2)

Use \(s\) lanes of equal length \(l\ge1\), and multiply all field values by \(b^{l-1}\). In each lane the integer representatives with cap \(K\ge K_0\) contain every integer in an open interval of radius
\[
                 \tfrac12(K+2-|a|-|b|)\sum_{i<l}|a|^i|b|^{l-1-i}.
\]
This is exactly the one-dimensional rounding proof of (4), now applied before reduction. The intervals can be filled independently at their corresponding original positions. After the coordinate scaling by \(\rho^i\), each half-side is at least \((K+2-|a|-|b|)M^{l-1}/2\). If this exceeds the covering radius, all field cosets have representatives there. Since \(\rho^{(s-1)/2}\le\sqrt{M}\), rounding \(l\) upwards gives the asserted upper bounds. For the opposite bound at any width \(j\), a lane of length \(l\ge1\) has at most \(1+K M^l/(M-m_0)\le (K+1)M^l\) integer representatives after clearing denominators. The product over nonempty lanes bounds the field support by \((K+1)^s M^j\). At \(K=K_0\), \(\ln(K+1)\le\ln(2M)\), proving (5).

There is also an all-prime lower bound on the first half-target width \(j\) when \(b\) is odd, including when the binomial is reducible:
\[
 Q\le (j-1)\ln M+
       s\ln\!\left(\frac{(2K+1)M}{M-m_0}\right)
        +\frac{s}{2}\ln\min(s,j).                                       \tag{6}
\]
Indeed the resultant of \(bT^s-a\) with the target word \(G=2U-1\) is odd, since modulo two the latter polynomial is \(1\) and the former preserves its leading coefficient. If the congruence holds that resultant is a nonzero multiple of \(p\). Average \(|G|^2\) over the \(s\) roots of \(bT^s-a\). Orthogonality gives the sum of squares of at most \(\min(s,j)\) lane amplitudes. Each amplitude is bounded by \((2K+1)M/(M-m_0)\) times \(\max(1,(|a|/|b|)^{(j-1)/s})\) by the geometric series on that lane. The geometric mean of \(|G|\) is at most its quadratic mean. Including the leading-coefficient factor \(|b|^{\deg G}\) in the resultant gives (6). In particular at the actual reductions of \((2/3)^{1/s}\), with cap four, the first half and full coverage both have width \((1+o(1))Q/\ln3\) provided \(s\ln(2s)=o(Q)\).
