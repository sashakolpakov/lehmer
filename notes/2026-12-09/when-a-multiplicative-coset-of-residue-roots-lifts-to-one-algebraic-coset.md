# When a multiplicative coset of residue roots lifts to one algebraic coset

Let \(P\in\mathbb Z[T]\) be monic and separable of degree \(d\ge1\), with nonzero constant term. Write \(H=\ln M(P)\), \(\Delta=\operatorname{disc}P\), and let \(p\) be prime. Fix **one** embedding \(\overline{\mathbb Q}\to\overline{\mathbb Q}_p\) and its reduction map on integral elements. Let \(m\ge1\) be prime to \(p\), take a primitive \(m\)-th root \(\zeta\) in characteristic zero, and denote its reduction by \(\bar\zeta\), which still has order \(m\).

Suppose \(R\) distinct geometric roots of \(P\bmod p\) belong to a coset \(y\langle\bar\zeta\rangle\), \(y\ne0\). Put

\[
 B=\frac{d\ln(2d)+(4d-2)H}{\ln p},\qquad
 V=v_p(\Delta).
\]

Then there is **one** characteristic-zero coset of \(\mu_m\) containing roots of \(P\) that reduce at the fixed place to at least

\[
                 \frac{R^2-(m-1)B}{R+V}                                  \tag{1}
\]

of the specified positions, for \(R>0\). Only a positive lower bound is informative. In particular a full residue coset has at least \(m-B-V\) positions in one native coset.

If \(P\) is irreducible and the residue coset is full, then

\[
   m>B+V+\sqrt{(B+V)^2+V^2}
   \quad\Longrightarrow\quad P(T)=P_{\alpha^m}(T^m)                     \tag{2}
\]

for any root \(\alpha\), where the polynomial on the right uses the monic minimal polynomial of \(\alpha^m\). The original coset then lifts in full and all its residue roots are simple. When \(d\le\lceil\log_2p\rceil\) and \(H\le C\), both \(B,V=O_C(\ln(2d))\), so a complete coset of size greater than a suitable \(C\)-dependent multiple of \(\ln(2d)\) forces this exact composition. No prior field-stability or unramifiedness assumption on \(P\) enters (1) or (2).

## Charging the missing matches between rotations

For \(1\le k<m\) let \(P_k(T)=\zeta^{kd}P(T/\zeta^k)\). Take the monic gcd \(G_k\) of \(P\) and \(P_k\) over \(\mathbb Q(\zeta^k)\), and the two coprime monic cofactors \(A_k=P/G_k,\ C_k=P_k/G_k\). Their coefficients are algebraic integers because their roots are integral. Their common degree \(a=d-\deg G_k\) depends only on the order \(t\) of \(\zeta^k\). When \(a=0\) give the cofactor resultant value one.

Work first at order \(t>1\) dividing \(m\). The nonzero algebraic integer \(L_k=\operatorname{Res}(A_k,C_k)\) has conjugates indexed, with field multiplicities, by **all** primitive \(t\)-th rotations: an embedding of \(\mathbb Q(\zeta^k)\) sends the two monic cofactors to the corresponding cofactors of the rotated pair. Consequently their product is a nonzero rational integer up to sign. For each such embedding the \(2a\) roots of \(A_k C_k\) are distinct, and their total logarithmic Mahler measure is at most \(2H\), by taking subsets of the two rotated root lists. The Vandermonde determinant and Hadamard's inequality give, when \(a>0\),

\[
 \ln |L_k|\le a\ln(2a)+(4a-2)H
      -\tfrac12\ln|\operatorname{disc}A_k\,\operatorname{disc}C_k|.
\]

This follows by factoring the discriminant of the product. The individual cofactor discriminants are nonzero algebraic integers, with absolute norms at least one; only **after summing over all embeddings** can their logarithms be dropped. Applying \(v_p(p)=1\) to the integer norm at the single fixed \(p\)-adic embedding yields

\[
  \sum_{\operatorname{ord}(\zeta^k)=t}v_p(L_k)
      \le \varphi(t)B.                                                     \tag{3}
\]

This does not require \(p\) to split in the cyclotomic field. The sum takes every conjugate in that chosen realization, and equals the valuation of the rational norm. If desired replace the numerator defining \(B\) at order \(t\) by \(a\ln(2a)+(4a-2)H\), or by zero for constant cofactors.

Write \(S\subseteq\mathbb Z/m\) for the selected positions. At \(x_j=y\bar\zeta^j\) let \(e_j\) be its geometric multiplicity and set

\[
     U_j=\{\zeta^{-j}\alpha:\ P(\alpha)=0,\ \bar\alpha=x_j\}.
\]

Reduction and rotation commute at the common place. Thus \(|U_j|=e_j\), and exactly \(|U_j\cap U_{j+k}|\) common **native** roots of \(P,P_k\) reduce to \(x_{j+k}\). No choice of a different prime to compare another pair is allowed. In particular at two simple positions there is a native equality exactly when their unique lifts satisfy \(\alpha_{j+k}=\zeta^k\alpha_j\).

After removing \(G_k\), the geometric gcd of the reduced cofactors at \(x_{j+k}\) has multiplicity
\(\min(e_j,e_{j+k})-|U_j\cap U_{j+k}|\). The sum of these nonnegative integers over \(j,j+k\in S\) is at most \(v_p(L_k)\). Indeed the Sylvester matrix reduces with corank equal to the degree of that gcd, and each unit of corank costs at least one in determinant valuation. Its coefficients lie in the unramified extension \(\mathbb Q_p(\mu_t)\) since \(p\nmid t\), even if individual roots of \(P\) are ramified.

Let \(k_w\) be the number of sets \(U_j\), \(j\in S\), containing a given \(w\). Summing (3) through all orders gives

\[
  \sum_w k_w^2
   =\sum_{i,j\in S}|U_i\cap U_j|
   \ge R^2-(m-1)B .
\]

The diagonal comparison uses \(|U_j|\ge1\). For any fixed \(w\), the lifts \(\zeta^jw\) for the \(k_w\) positions are distinct. Also
\(\sum_w k_w=\sum_{j\in S}e_j\le R+V\): the corank of the integral Sylvester matrix for \(P,P'\) modulo \(p\) is at least \(\sum_j(e_j-1)\), including in inseparable reduction. Its determinant is the discriminant up to sign. Using \(\sum k_w^2\le(\max k_w)\sum k_w\) proves (1). The bound permits all the multiple roots to lie on the coset.

## Why irreducibility forces full alignment

Let \(R=m\). Every nonempty normalized class \(w\) has the same cardinality
\(e=[\mathbb Q(\alpha):\mathbb Q(\alpha^m)]\le m\) when \(P\) is irreducible. Indeed the conjugates over any one value of \(\alpha^m\) number exactly \(e\), differing by \(m\)-th roots of unity. If one of them reduces to the coset, all of them do. Their residues are distinct because they are nonzero and reduction is injective on \(\mu_m\). Their common normalization is precisely \(w\). Let \(c\) be the number of nonempty classes. Then \(m\le ce\le m+V\). If \(c\ge2\), the square count gives

\[
    m^2-(m-1)B\le c e^2\le (m+V)^2/2.
\]

This contradicts the strict hypothesis of (2). Thus \(c=1\) and \(e=m\). All \(m\) roots in the coset are simple. Finally \(P\) divides \(P_{\alpha^m}(T^m)\) over \(\mathbb Q\), and their degrees are equal. The stated order of magnitude of \(V\) follows from \(\ln|\Delta|\le d\ln d+(2d-2)H\).

The source may vary with \(p\) in these finite inequalities. The conclusion concerns a multiplicative coset of roots of the **same** polynomial. [Power-order discriminants and residue multiplicities](../../solved-conjectures/research/lehmer-mahler-measure/ramified-residue-multiplicities-in-prime-power-order-indices.md)
