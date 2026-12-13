# How many sparse binary endpoints can lie in one affine multiplicative subgroup?

Let \(n=\lceil\log_2p\rceil\), \(Q=\ln p\), and let \(x\in\mathbb F_p^\times\) have order greater than \(\sqrt p\). Write \(v=-n^{-1}\ln\Pr(B(x)=B'(x))\) for two independent fair binary words on positions \(0,\ldots,n-1\). For \(K\ge1\) use the larger set of signed endpoints
\[
 \Sigma_K(x)=\{U(x):U\in\mathbb Z[T],\ \deg U<n,\ \|U\|_1\le K\},
\]
including zero. In particular the result applies to binary sums using at most \(K\) distinct original sites. Repeated signed steps are allowed in \(\Sigma_K\).

Suppose \(v\) is sufficiently small. At **every** sufficiently large eligible prime there is a nontorsion unit \(\alpha\), of degree \(d\) and log Mahler measure \(H\), reducing to \(x\) at one fixed place, with
\[
 H\ll v,\qquad d\ll nv\,\frac{\sqrt{\ln L}}{L^{3/2}},\qquad L=\ln(1/v).
                                                               \tag{1}
\]
Use the marked irreducible factor in the all-prime inverse and its many-prime degree bound. Its measure is at most that of the entire monic unit polynomial. We keep the same field \(F=\mathbb Q(\alpha)\) and prime place for all subsequent tests. [All-prime inverse, (1)–(2)](../../solved-conjectures/research/lehmer-mahler-measure/what-many-simultaneous-power-relations-cost-in-one-binary-word.md) · [Degree ceiling, (6)](fair-binary-growth-from-several-prime-directions-at-common-precision.md#original-prime-degree-ceiling)

For every \(m\mid p-1\), let \(G_m\) be the order-\(m\) subgroup of the multiplicative group. For any \(c\in\mathbb F_p,\ a\in\mathbb F_p^\times\) put
\[
 B=\Sigma_K(x)\cap(c+aG_m),\quad b=|B|,\qquad
 \Gamma=\langle(u-c)/(w-c):u,w\in B\rangle,\quad t=|\Gamma|.
\]
If \(b\ge2\), then \(b\le t\mid m\). Set \(C_K=d\ln(6K^2)+2(n-1)H\).
If
\[
 \binom{b+1}{2}>m,\qquad
 \frac bm>\frac{9C_K}{Q-d\ln2},                                      \tag{2}
\]
then \(\Gamma\) lies in the reduction of the roots of unity in \(F\) at the marked place. The denominator in (2) is positive by (1). In particular all the subgroups detected by (2), for arbitrary choices of \(K,m,c,a\) at this same mark, satisfy
\[
 \varphi\big(\operatorname{lcm} t\big)
 \ \le [F\cap\mathbb Q^{\mathrm{ab}}:\mathbb Q]
 \ \ll H\left(\frac{\ln(2d)}{\ln\ln(5d)}\right)^4.                    \tag{3}
\]
The left inequality is intended for a nonempty family. For example, for bounded \(K\), any fixed positive density of sparse endpoints on one affine copy of a **prime-order** subgroup with \(m\ge(\ln n/\ln\ln n)^4\) forces \(v\gg_{K,b/m}1\), uniformly at the natural width. The same conclusion holds for composite \(m\) if \(\min_{t\mid m,\ t\ge b}\varphi(t)\ge(\ln n/\ln\ln n)^4\). The hypotheses test actual distinct endpoints even if their supporting words overlap arbitrarily. The density condition is additional, and is not known to hold for every high-order multiplier.

## Recovering the unknown center

For each \(u\in B\) choose one integer tape \(U_u\) of cost at most \(K\). Products \((u-c)(w-c)\) on the \(\binom{b+1}{2}\) unordered pairs with repetition take at most \(m\) values. Under (2) choose distinct unordered pairs \((u,w),(z,v_0)\) with the same product. Their sums differ, since two pairs of field elements with the same sum and product are the same unordered pair. Put
\[
 D=U_u+U_w-U_z-U_{v_0},\qquad N=U_uU_w-U_zU_{v_0}.
\]
Then \(D(x)\ne0,\ c=N(x)/D(x)\). Each \(Z_h=D U_h-N\) has degree at most \(2(n-1)\), one-norm at most \(6K^2\), and \(Z_h(x)=D(x)(h-c)\ne0\). Ratios of these tapes realize every original centered ratio with the same normalization. For a center already in \(\Sigma_J(x)\), simply take \(Z_h=U_h-U_c\). This removes the first condition in (2) and replaces \(C_K\) by \(d\ln(K+J)+(n-1)H\), also allowing \(J=0\) for center zero.

## Lifting the entire multiplication law

Let \(R=\{(u-c)/(w-c):u,w\in B\}\). This symmetric generating set of \(\Gamma\) contains the identity and has size at least \(b\). Its Cayley diameter \(s\) is strictly less than \(3t/|R|\le3m/b\). Indeed the unit balls at every third vertex of a shortest path realizing the diameter are disjoint, and there are \(\lfloor s/3\rfloor+1>s/3\) of them.

Represent each \(g\in\Gamma\) by exactly \(s\) ratios of the \(Z_h\), padding with identities. The native quotient \(Y_g\in F^\times\) is well defined at the fixed place and reduces to \(g\), because every chosen numerator and denominator has nonzero residue. For \(g_1g_2=g_3\), cross-multiplication gives a polynomial \(V\) vanishing at \(x\), of degree at most \(6s(n-1)\) and one-norm at most \(2(6K^2)^{3s}\). If \(V(\alpha)\ne0\), its absolute norm is a nonzero integer divisible by \(p\). Multiplying \(|V(\sigma\alpha)|\le\|V\|_1\max(1,|\sigma\alpha|)^{\deg V}\) over all embeddings gives
\[
 Q\le d\ln2+3sC_K.
\]
This contradicts (2). Therefore \(Y_{g_1}Y_{g_2}=Y_{g_3}\) on the entire multiplication table. Reduction is the inverse on this image, so we have embedded \(\Gamma\) as a finite group in \(F^\times\). In particular \(F\) contains a primitive \(t\)-th root of unity. Combining all such cyclotomic subfields in the same \(F\) proves the first inequality of (3). This argument uses no union bound on elements, multiplication rules, affine maps or orders.

For the second inequality of (3), write \(A=[F\cap\mathbb Q^{\rm ab}:\mathbb Q]\). The degree of \(\alpha\) over this abelian base field is \(d/A\). The relative height lower bound gives \(H/d\gg(A/d)(\ln\ln(5d)/\ln(2d))^4\), using comparability to a decreasing function for the logarithm ratio. The fourth power in this form uses Rovera's relative height theorem. The previously published Amoroso–Delsinne estimate gives the same result with \((\ln(2d))^4/(\ln\ln(5d))^3\) on the upper side of (3). [Relative height bounds and their precise versions](what-complete-primitive-partition-counts-force-at-one-multiplier.md#which-fields-permit-only-finitely-many-native-collision-patterns)

To check the fixed-density example, along any countersequence with \(v\to0\), (1) gives \(C_K/Q=o(1)\). Positive density and \(m\to\infty\) imply both inequalities in (2). For prime \(m\), two distinct intersection points generate the full subgroup by their ratio, giving \(t=m\). But the right side of (3) is \(o((\ln n/\ln\ln n)^4)\) by (1), including when \(d\) stays bounded. This contradicts the hypothesized subgroup order. More generally, for any prime \(m\) with \(m-1>[F\cap\mathbb Q^{\rm ab}:\mathbb Q]\), the actual count satisfies
\[
    b\le\max\left\{\sqrt{2m},\frac{9m C_K}{Q-d\ln2}\right\}.           \tag{4}
\]
For a known sparse center zero or otherwise, the first term can be replaced by 1, with the smaller cost specified above.

## Removing the degree and subgroup-order thresholds for bounded sparsity

There is an absolute \(C\) such that with \(J_K=\exp(C K^5\ln(2K))\), **every** affine subgroup in the original field satisfies
\[
 b\le \max\left\{J_K,\sqrt{2m},\frac{9mC_K}{Q-d\ln2}\right\}.             \tag{5}
\]
The square-root term can be dropped for a known sparse center, using the cost stated after (2). Consequently if \(K\) is bounded, \(m\to\infty\) arbitrarily slowly, and \(b/m\ge\delta>0\), then \(v\ge c_{K,\delta}>0\). This holds for every subgroup order, without a primality assumption on \(m\). The estimate (5) also applies for increasing \(K\), and \(J_K=m^{o(1)}\) when \(K=o((\ln m/\ln\ln m)^{1/5})\).

Here is the characteristic-zero input. Fix any nontorsion complex number \(\alpha\ne0\), \(c_0\in\mathbb C\) and \(a_0\in\mathbb C^\times\). At most \(J_K\) different roots of unity \(\zeta\) can satisfy
\[
        c_0+a_0\zeta=\sum_{i=1}^k \epsilon_i\alpha^{j_i},
       \qquad 0\le k\le K,\quad \epsilon_i\in\{1,-1\},\quad j_i\in\mathbb Z.
                                                                         \tag{6}
\]
Allow repeated exponents. Choose a smallest vanishing subsum containing \(a_0\zeta\), dropping the constant term if \(c_0=0\). It has no proper nonempty vanishing subsum, since either that subsum or its complement would give a smaller one containing \(a_0\zeta\). Divide by \(a_0\zeta\) and move all other terms to the other side. There are at most \(K+1\) ordered variables, each \(\alpha^j/\zeta\) or \(1/\zeta\), and the signs and presence of the constant give only \(\exp(O(K))\) coefficient patterns. These variables lie in a multiplicative group of rank at most \(K+1\), allowing all torsion. The quantitative unit equation theorem gives at most \(\exp(C K^5\ln(2K))\) nondegenerate tuples for each pattern. In one variable the value is determined directly. Every tuple determines \(\zeta\), because \(\alpha^j/\zeta=\alpha^{j'}/\zeta'\) implies \(j=j'\) and \(\zeta=\zeta'\). This proves (6) after enlarging \(C\). [Amoroso and Viada, Theorem 6.2](https://iris.unito.it/retrieve/handle/2318/1944876/1212223/Duke5.pdf#page=27) · [Use for sparse power sums with variable exponents](how-often-a-short-power-walk-can-enter-a-progression-of-smaller-rank.md)

Under (2), choose an anchor \(h_0\in B\). Use the single ratio \(Z_h/Z_{h_0}\), padded with identities, as the designated representative of \((h-c)/(h_0-c)\). These group elements are distinct as \(h\) varies. The multiplication-table proof puts all the native ratios in \(\mu(F)\). Since \(D(\alpha)\ne0\), every originally chosen \(U_h(\alpha)\) belongs to one affine coset of \(\mu(F)\), with center \(N(\alpha)/D(\alpha)\) and nonzero scale \(Z_{h_0}(\alpha)/D(\alpha)\). Their distinct prime reductions make them distinct. Apply (6) in any one complex embedding to obtain \(b\le J_K\). This proves (5).

There is also an all-order bound without a square-root *in the order*. Put \(w=(d\ln(8K)+(n-1)H)/Q\). If \(\varphi(m)w<1\), then \(b\le J_K\) without the two density hypotheses in (2). Indeed lift the elements \((h-c)/a\) to \(\zeta_h\in\mu_m\) at the fixed place, uniquely since \(m\mid p-1\). For two distinct anchors \(u,v\), all the equations
\[
  (U_h-U_u)(\zeta_v-\zeta_u)=(U_v-U_u)(\zeta_h-\zeta_u)
\]
hold exactly over \(F(\mu_m)\) at \(\alpha\). Otherwise the nonzero difference is integral, has norm divisible by \(p\), and its absolute log norm is at most
\([F(\mu_m):F](d\ln(8K)+(n-1)H)<Q\). The equalities put the native endpoints in one affine root-of-unity coset, so (6) applies. In the remaining orders \(m\ge1/w\), hence \(\sqrt{2m}\le m\sqrt{2w}\). Consequently, using (1) to keep \(Q-d\ln 2\gg Q\),
\[
 b\le J_K+C' m\sqrt w\qquad (0<w\le1)                                  \tag{7}
\]
with absolute \(C'\). This controls all affine copies at every slow prime, including fixed orders larger than the absolute threshold \(J_K\). For a known sparse center, (5) already gives a term linear in the corresponding normalized cost.

## A linear incidence bound at every order, with arbitrary center

In fact the loss is linear in \(w\) for **all** centers and orders. With \(t\) the size of the group generated by the ratios of the actual hits, one has
\[
                   b\le\max\{J_K,\ 84 w t\},\qquad t\le m.              \tag{8}
\]
If the marked field \(F\) has any real embedding, \(J_K\) in (8) can be replaced by **two, at every \(K\)**. In this case even three distinct sparse endpoints cannot lie on one affine copy of a subgroup of order \(m<3/(84w)\). Since collision entropy bounds log support from below, the fixed positive fair rate forced by (8) also gives exponentially many original binary endpoints.

Assume \(b\ge3\). Let \(j\ge2\) be the *least* multiset size with a collision between products of centered residues \(h-c\), \(h\in B\). It exists because every size has at most \(t\) different products, all lying in one multiplicative coset. Write \(I,I'\) for two such multisets of size \(j\). Over \(F\) define
\[
 f(Y)=\prod_{h\in I}(Y-U_h(\alpha))-\prod_{h\in I'}(Y-U_h(\alpha)).
\]
Its coefficients are integral, its degree is at most \(j-1\), and its reduction at the fixed place is a nonzero polynomial having \(c\) as a root. Nonvanishing follows from unique factorization over the residue field and the distinct multisets of distinct labels. Some root \(\gamma\) of \(f\) therefore reduces to \(c\) at an extension of the fixed place. Indeed, homogenize \(f\) and factor it over the algebraic closure of the local field. Normalize each linear factor to have Gauss norm one. The remaining scalar is a unit, since \(f\) has a unit coefficient. The reductions of the factors then account for every projective residue root, including the finite point \(c\).

Put \(e=[F(\gamma):F]\le j-1\), let \(h_{\rm W}\) be absolute logarithmic Weil height, and set \(A=\ln(8K)+(n-1)H/d\), so \(dA=wQ\). Then
\[
                 e\,h_{\rm W}(\gamma)\le \ln2+jA.                       \tag{9}
\]
To verify this, write \(f=a_f\prod_i(Y-\gamma_i)\) in a number field containing all roots. At a finite place its Gauss norm \(|a_f|\prod_i\max(1,|\gamma_i|)\) is at most one. At each archimedean embedding extending \(\sigma:F\to\mathbb C\), its Mahler measure is at most the one-norm of \(f^\sigma\), hence at most \(2[1+K\max(1,|\sigma\alpha|)^{n-1}]^j\). Sum the logarithms with the normalized local degrees. The contributions of \(a_f\) cancel and the \(e\) conjugates over \(F\) of \(\gamma\) supply \(e\,h_{\rm W}(\gamma)\). The average of \(\ln^+|\sigma\alpha|\) is \(H/d\). This proves (9) even for a ramified, nonintegral root at other places.

Let \(s\) be the diameter in the ratio generating set \(R\) as above. All \((j-1)\)-fold multisets have **distinct** centered products. After division by \((h_0-c)^{j-1}\) for a fixed \(h_0\in B\), these give distinct elements of the ball \(R^{j-1}\). The balls of radius \(j-1\) at every \((2j-1)\)-st vertex on a diameter geodesic are disjoint. Hence
\[
 js<\frac{j(2j-1)t}{\binom{b+j-2}{j-1}}\le\frac{12t}{b}.              \tag{10}
\]
For the last inequality \(\binom{b+j-2}{j-1}/b\) is nondecreasing for \(b\ge3\) and is \(j(j+1)/6\) at \(b=3\). Thus the cost of recovering a center of higher algebraic degree is paid by the larger balls forced by the absence of an earlier collision.

Now lift the centered coordinates as \(U_h(\alpha)-\gamma\), all nonzero at the fixed residue place. Choose the \(s\)-step representatives of \(\Gamma\) with the one-step anchor ratios as before. For a multiplication-table entry let \(Z\) be the difference of the two cross-multiplied products, each with \(3s\) factors of the form \(U_h(\alpha)-\gamma\). It vanishes at the residue place. If it is nonzero in \(F(\gamma)\), then \(de\,h_{\rm W}(Z)\ge Q\) by the contribution of that place to \(h_{\rm W}(1/Z)\). At every finite place all \(U_h(\alpha)\) are integral, and at every archimedean place they share the bound \(K\max(1,|\sigma\alpha|)^{n-1}\). Consequently
\[
 h_{\rm W}(Z)\le\ln2+3s\big(A+h_{\rm W}(\gamma)\big),\qquad
 de\,h_{\rm W}(Z)\le7js\,dA.
\]
The second inequality uses (9), \(e\le j-1\), and \(s\ge1\). If \(b>84wt\), (10) rules this out. Thus every entry lifts, and all \(U_h(\alpha)\) lie in one affine root-of-unity coset in \(F(\gamma)\) with center \(\gamma\). Equation (6) now gives \(b\le J_K\), proving (8). If \(F\) embeds in \(\mathbb R\), extend that embedding into \(\mathbb C\) on \(F(\gamma)\). All the distinct endpoints are real there, and the affine root-of-unity coset lies on a circle of strictly positive radius, which has at most two real points. This proves the last assertion, without a unit equation bound.
