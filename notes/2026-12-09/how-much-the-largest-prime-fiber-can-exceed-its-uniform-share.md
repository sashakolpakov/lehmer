# How much the largest prime fiber can exceed its uniform share

Let \(Y_n(x)\) be the number of endpoints of the binary word on \(1,x,\ldots,x^{n-1}\) in \(\mathbb F_p\). Give its digits independent fair laws and write \(E_\infty(x)=-\ln\rho_x\), where \(\rho_x\) is the largest endpoint mass. A marked monic irreducible integer unit polynomial \(P\) satisfies \(P(x)=0\bmod p\). Put \(d=\deg P\), \(H=\ln M(P)\), and
\[
 \Delta_+(P)=\max\{0,d\ln d-\ln|\operatorname{disc}P|\}.
\]
At every marked prime and every \(n\ge d\),
\[
 0\le\ln Y_n(x)-E_\infty(x)
 \le n[H-I(H)]+d\ln(Cn/d)+\tfrac12\Delta_+(P).                 \tag{1}
\]
Here \(C\) is absolute and \(I(H)=H-\tfrac23H^2+O(H^3)\) near zero. In particular at any fixed \(P\), the upper limit of the normalized difference over all marked reductions as \(n\to\infty\) is at most \(H-I(H)\).

## Reduction of a finite law

Let \(\pi\) be an additive homomorphism and let a law on a finite support \(S\) have peak \(\rho\). Choose one element \(a\in S\) per image in \(\pi S\), forming \(A\). The preimage in \(S\) of an image atom of maximum mass \(\rho'\) is a set \(B\) of size at least \(\rho'/\rho\). Addition on \(A\times B\) is injective. Indeed, applying \(\pi\) to an equality first determines \(a\), since \(B\) has constant image, then cancellation determines the other summand. Hence
\[
                      |\pi S|\,\rho'\le |S+S|\,\rho.             \tag{2}
\]
This holds with arbitrary fiber mergers.

Take \(S=S_n(\alpha)\subset\mathbb Z[\alpha]\) at a root of \(P\), with the reduction \(\alpha\mapsto x\). Subtracting \(\sum_{j<n}\alpha^j\) from \(S+S\) gives exactly the set of ternary sums with coefficients in \(\{-1,0,1\}\). Its log cardinality is at most \((n-1)H+d\ln(Cn/d)+\Delta_+(P)/2\). The fair law on \(S\) has peak at most \(e^{-nI(H)}\). Inserting these estimates into (2) proves (1). [Ternary zonotope bound, equation (3)](../../solved-conjectures/research/lehmer-mahler-measure/how-long-the-full-binary-partition-lifts-at-a-slow-prime-multiplier.md#when-the-degree-and-discriminant-remove-the-logarithmic-loss) · [Largest-atom bound and the function \(I\)](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## The observed gap at the original prime width

Let \(n=\lceil\log_2 p\rceil\), \(\operatorname{ord}_p(x)>\sqrt p\), and \(E=-\ln\sum_z\Pr(X_n(x)=z)^2\). Along every sequence of such marks with \(v=E/n\to0\), put \(L=\ln(1/v)\). Let \(D\) be the full integral plateau polynomial selected by the all-prime inverse at this particular mark. Uniformly along the sequence,
\[
 0\le \ln Y_n(x)-E_\infty(x)
 \le \frac12\min_{\substack{P\mid D\ {\rm monic\ irreducible}\\P(x)=0\bmod p}}
              \Delta_+(P)
       + O\!\left(E\sqrt{\frac{\ln L}{L}}\right).                 \tag{3}
\]
The same \(D\) supplies both required estimates. It is monic integral with unit constant coefficient, \(D(x)=0\bmod p\), \(\deg D=O(E)\), and \(\ln M(D)\ll v\). Thus there is a marked irreducible factor and every such \(P\) has \(H\le\ln M(D)\ll v\). If \(P=\Phi_j\), the order of \(x\) divides \(j\), so \(\deg P=\varphi(j)\ge \sqrt{j/2}>p^{1/4}/\sqrt2\), impossible for large \(p\). Each marked \(P\) is therefore nontorsion. The plateau comparison gives \(E_n(P)\le E_n(D)\le E+o(E)\) for their native fair collision entropies. Applying the several-prime precision bound to \(P\) gives \(d\ll E\sqrt{\ln L}/L^{3/2}\), uniformly over these same factors. [Plateau degree, measure and the all-mask comparison, equations (1)–(2)](../../solved-conjectures/research/lehmer-mahler-measure/what-many-simultaneous-power-relations-cost-in-one-binary-word.md) · [Plateau selection at the original width](../../solved-conjectures/research/lehmer-mahler-measure/how-much-an-added-block-reduces-collision-at-a-slow-prime-multiplier.md#paying-for-the-degree-of-the-selected-polynomial) · [Several-prime degree ceiling, equation (6)](fair-binary-growth-from-several-prime-directions-at-common-precision.md#original-prime-degree-ceiling)

Now \(n[H-I(H)]=O(Ev)\). For \(C\ge e\), \(d\ln(Cn/d)\) increases for \(0<d\le n\). Substituting the degree upper bound gives \(O(E\sqrt{\ln L/L})\), since \(n/E=e^L\). Applying (1) to each marked factor proves (3).

If the minimum deficit in (3) is \(o(E)\), then \(\ln Y_n(x)=E_\infty(x)+o(E)=(1+o(1))E\). Indeed \(E_\infty(x)\le E\le\ln Y_n(x)\). Every Rényi entropy, including Shannon entropy, consequently has this same leading term, uniformly in its order in \([0,\infty]\). Estimate (3) applies at every prime in the stated regime. The first-order equivalence requires the indicated discriminant condition.
