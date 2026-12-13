# The height lost by an ordinary marked-fiber exchange

Let D be the full canonical relation at a sufficiently slow high-order prime mark x, N its original binary width, h=E_N(x)/N, and d_D=deg D. Let P be an irreducible factor of D with P(x)=0 mod p. A local mask J fits in [0,t−1], and its B translates J+it, 0≤i<B, all fit inside the original width; one can take B=floor(N/t). Draw a fair binary word on J and independently resample it conditional on its native P endpoint. Let V be the difference polynomial. Its P fiber is sampled in proportion to its ordinary mass. Set G_V=D/gcd(D,V), using the monic rational gcd and G_0=1. With absolute constants,

    E_V ln M(G_V) ≤ C d_D ε(h)/B,      ε(h)=exp(−c exp(c′/h)).          (1)

This accounts simultaneously for all factors and multiplicities. The proof gives an additive inequality for the Shannon entropy of one ordinary binary input.

## Independent swaps and a common contrast

More generally take any monic integral unit polynomial D with a monic divisor P, and let W_D,W_P be the ordinary endpoints of one fair word. On each of the B masks independently draw an unordered pair of local words by sampling the preceding exchangeable conditional law and forgetting its orientation. Choose a fair orientation per pair, including a redundant bit on identical pairs; only the first word of each oriented pair enters the physical input. Fill the complement by independent fair bits. The input is exactly ordinary fair. Given the unordered pairs and the complement, its P endpoint is fixed, and its D endpoint is a fixed translate of an independent fair sum of the selected contrasts. The entropy of this sum is insensitive to reversing any contrast (complement the corresponding fair bit). Thus H(W_D|W_P) bounds below the average entropy f(X) of a sum with directions X_i=(i,T^{it}V_i mod D), where the V_i are independent copies of V.

For any finite set S of tagged directions put f(S)=H(Σ_{u∈S}ξ_u u) using independent fair bits and Shannon entropy in nats. Each increment from adding u equals the mutual information between ξ_u and the resulting sum. Adding independent noise can only decrease this information, so f is monotone and submodular. Draw independently of X a set Y with directions (i,T^{it}V mod D) using a single synchronized V. Its i-th marginal is that of X_i. With X_{−i} omitting the i-th element,

    E f(Y) ≤ E f(X)+Σ_i E[f(X_{−i}∪{Y_i})−f(X_{−i})]
           = E f(X)+Σ_i E[f(X)−f(X_{−i})] ≤ 2 E f(X).

The first line follows by adding Y to X and using decreasing marginals; it remains valid for coincident elements. The last inequality charges each deletion increment at most the increment when building X in any fixed order. Hence for this single physical word,

    H(W_D) ≥ H(W_P)+(1/2) H(Σ_{i<B} ξ_i T^{it} V mod D | V).            (2)

Here the ξ_i are independent fair bits independent of V. General disjoint translates may replace this progression, with their actual exponents on the right.

## Cyclic modules and the cost of all missed factors

For fixed V, an integral polynomial A satisfies A(T^t)V(T)=0 mod D exactly when G_V divides A(T^t). Let C_{V,t} be the minimal polynomial of multiplication by T^t on Q[T]/G_V, using C_{V,t}=1 at G_V=1. Thus the conditional entropy in (2) is the average of the exact B-site Shannon entropy modulo C_{V,t}: its binary equality relation is polynomial divisibility by C_{V,t}. The roots of C_{V,t} are the images z^t of roots z of G_V, with multiplicity the maximum among their preimages, because T^t−z^t has a simple zero at each nonzero preimage in characteristic zero. It follows that C_{V,t} is an integral monic unit polynomial. Each image has at most t preimages and ln⁺|z^t|=t ln⁺|z|, so ln M(C_{V,t})≥ln M(G_V), including at degree drops and repeated roots.

For every monic unit polynomial C the B-site collision entropy is ≥cB min(1,ln M(C)) with c absolute. The first min(deg C,B) sites independently cost ln2. Afterwards the native one-bit increment is at least ln[2/(1+exp(−s/2))], where 1+s is the consecutive Gram determinant ratio. By the complementary coefficient-lattice identity this is the squared least L² norm of C times a monic real polynomial of the specified degree, hence ≥M(C)² by Jensen. The constants are absolute even for repeated roots; at C=1 use nonnegativity. Shannon entropy bounds collision entropy below in the sense H_Shannon≥E_collision. Therefore the conditional entropy on the right of (2) is at least cB E_V min(1,ln M(G_V)).

For the canonical full plateau use its padded projection whose kernel on the original N sites is exactly the D-multiples. The standard Shannon decoder gives H(W_D|word at x)≤ln Σ_{z∈Γ′} exp(−||z||²/2)≤C d_D ε(h), with Γ′ the intersection of the projected modular lattice with the span of the padded original input, of rank at most d_D. Indeed the centered projected fair input is 1/4-subgaussian in each unit direction. Its affinity with a shift by z is at most exp(−||z||²/2) by exponential tilting and Cauchy–Schwarz. The conditional Rényi-half entropy on each lattice coset bounds Shannon entropy by the indicated log theta sum, and the inherited weak stability supplies the last inequality. The word at x is a function of W_P, so the same upper bound applies to H(W_D|W_P). Finally ln M(G_V)≤ln M(D)≪h<1 for sufficiently small h. This proves (1).

For any irreducible F|D with root γ, define η=Pr(F does not divide V). On that event the synchronized contrast sum projects to the entire B-site Shannon entropy H_B(γ^t), since multiplication by V(γ) is injective. Thus η H_B(γ^t)≤2C d_D ε(h), independently of the degree or width. If D=P all these conditional gains vanish. The theorem leaves open whether a local P fiber distinguishes an additional active factor with sufficient probability.

Archive inputs: “When a modular binary collision is already an algebraic collision”, ordinary Shannon decoder (5); “How much an added block reduces collision at a slow prime multiplier”, rank-sensitive full plateau and one-bit Gram increment; “The prediction lengths of a power polynomial add fair binary entropy on the original sites”, the Jensen lower bound on each prediction length.
