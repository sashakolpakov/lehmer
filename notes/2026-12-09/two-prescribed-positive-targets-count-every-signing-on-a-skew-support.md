# Two prescribed positive targets count every signing on a skew support

Let \(v_i\), \(i\in J\), be an indexed list of \(n\) elements of an abelian group in which multiplication by two is injective. Write \(v(A)=\sum_{i\in A}v_i\). A signing on a nonempty support is a return if its signed sum vanishes. Call the support skew if it admits a returning signing whose negative set has size at most \(\delta\) times the support size, with \(0<\delta<1/2\). Put \(Z_{\rm sk}(t)=1+\sum_Wt^{|W|}\), summing over **every** returning signing of every nonempty skew support. For \(M\le n\) let \(Z_{\rm sk}^{\le M}\) restrict this sum to sizes at most \(M\).

For a fixed minority set \(B\), a reference signing gives a positive set \(A\) with \(v(A)=v(B)\). Compare it with the signing actually being counted. Split \(A=A_1\sqcup A_2\) and \(B=B_1\sqcup B_2\) according to agreement and disagreement of the two signings. Adding and subtracting their equations gives
\[
                              v(A_i)=v(B_i)\quad(i=1,2).
\]
The four labeled sets recover the observed signing. Choose one reference per support, then drop all disjointness in the resulting upper count. In particular, if \(C_j\) bounds the number of positive \(j\)-site representations of any one target, with \(C_0=1\), the number of observed signings of size \(m\) admitting a reference of minority size \(u\) is at most
\[
                  \binom nu2^u\sum_{j=0}^{m-u}C_jC_{m-u-j}.                 \tag{1}
\]
Multiplicity of sites or of possible reference signings does not affect the bound. All statements apply directly to \(v_i=x^i\) in an odd prime field, on any physical mask.

## A finite prime test using only positive subset sums

Let \(\Phi_M(z)=\max_y\sum_{A\subset J,\ |A|\le M,\ v(A)=y}z^{|A|}\), restricting the maximum to targets representable by at most \(\lfloor\delta M\rfloor\) sites, including zero. With \(q=(1-\delta)/\delta\), \(t>0\), and \(a\ge1\), one has
\[
                   Z_{\rm sk}^{\le M}(t)\le
                   \Phi_M(at)^2(1+2t a^{-q})^n.                          \tag{2}
\]
Indeed \(|A|\ge q|B|\), so the monomial for the two positive sets can be weighted at \(at\) while minority sites are weighted at \(t a^{-q}\). Each minority site has two choices for its labeled part. Once these are fixed, the sums for the two target dictionaries are at most \(\Phi_M(at)^2\), including when either set is empty. If the observed mask has no positive zero of size at most \(M\), the zero dictionary is exactly one. More generally, let \(F_{0,M}(z)\) be its positive zero dictionary including the empty set. Any positive representation is the disjoint union of a positive zero subset and a residual representation with no nonempty positive zero subsum, by taking a maximal such zero subset. Thus one can bound \(\Phi_M(z)\) by \(F_{0,M}(z)\) times the maximum residual dictionary at the same targets and cutoff. This keeps the cost of actual positive zeros explicit.

For example, let \(E\) be minus the log of the fair binary collision probability on this very list, and \(h=E/n\). A primitive return has no proper nonempty signed zero subsum. Let \(\mathcal P_\delta\) contain the actual positioned, oriented primitive returns having more than a \(\delta\) fraction of each sign. For \(M=n\) and \(0<t\le1/2\),
\[
 n[\ln(1+2t)-h]\le 2\ln\Phi_n(at)+n\ln(1+2t a^{-q})
                         +\sum_{W\in\mathcal P_\delta}t^{|W|}.             \tag{3}
\]
The normalized Fourier multiplier \((1+2t\Re\chi(v_i))/(1+2t)\) is nonnegative and dominates its value at \(t=1/2\). Their products integrate to the respective return probabilities. Hence the unrestricted return polynomial is at least \((1+2t)^n e^{-E}\). Decompose each signed return conformally into primitives by any fixed rule. The union of the skew primitives admits a skew signing by orienting their minorities consistently. Record that union with its original signs and the collection of the other primitives. The records reconstruct the signed word. Dropping disjointness gives a product of \(1+t^{|W|}\) over \(\mathcal P_\delta\), proving (3). This version requires neither a list of native factors nor bounds on the short primitive arities.

Suppose \(C_j\le K^j\) for \(j\le M\) on the required targets. Then \(\Phi_M(at)\le(1-atK)^{-1}\) for \(atK<1\). For \(t=(1+\eta)h/2\) and \(hK\le2-\kappa\), choose constants \(a>1\) and \(\eta_0>0\) depending only on \(\kappa>0\) with \(a(1+\eta_0)(2-\kappa)/2<1\). Uniformly for \(0\le\eta\le\eta_0\), (2) gives
\[
                \ln Z_{\rm sk}^{\le M}(t)
                     \le O_\kappa(1)+O_\kappa(nh)e^{-c_\kappa/\delta}.      \tag{4}
\]
At a positive Salem source with logarithmic measure \(H\), the full target dictionary has mass at most one already at \(z=1/C_+\), where \(C_+\le1+1/H\). For fixed small \(\delta\) put \(\eta=16\,2^{-1/\delta}\), \(t=(1+\eta)H/2\), and \(a=1/(t C_+)\). Taking \(H\to0\) after the fixed-source width limit gives
\[
 \limsup_{H\to0}\limsup_{n\to\infty}\frac{\ln Z_{\rm sk}(t)}{nH}
   \le (1+\eta)\left(\frac{1+\eta}{2}\right)^{(1-\delta)/\delta}
   =(2+o_{\delta\to0}(1))\,2^{-1/\delta}.
\]
The two-target bound thus pays less than \(\eta/2\) in the primitive-spectrum comparison. The existing fixed-arity tail argument gives \(\liminf_{H\to0}H Q_\delta\ge2/(1+2\eta)\), with \(Q_\delta\) the normalized base of primitive templates with both signs in the specified proportions. The finite identity (3) also applies when the capacities and coefficients are measured only in the prime field. [Salem capacity, template tail and prime transfer](how-many-positive-and-negative-sites-a-slow-salem-relation-needs.md) · [Critical weighted positive dictionary](the-digit-probability-at-which-the-empty-sum-stops-being-heaviest.md)

## An ordering test on the actual prime residues

For \(v_i\in\mathbb F_p^\times\), take any \(c\in\mathbb F_p^\times\) and positive integers \(w_i\equiv c v_i\pmod p\). Put
\[
 D=\max_{s>0}\frac1s\sum_{w_i\le s}w_i,\qquad
 L=1+\left\lfloor\frac{\sum_iw_i}p\right\rfloor,\qquad
 b=\max_w\#\{i:w_i=w\}.
\]
The maximum in \(D\) can be taken over the occupied integer weights. In the positive integers the number of \(j\)-site representations of any target is at most \(bD^{j-1}\) for \(j\ge1\). The case \(j=1\) starts the induction. At target \(s>0\), count each representation once by summing \(w_i/s\) over its occupied positions. After specifying \(i\), its residual representation has the prescribed target \(s-w_i\), and deleting \(i\) from the dictionary can only decrease the induction bound. Thus the factor added at each step is at most \(D\). Every modular target lifts to at most \(L\) integers in \([0,\sum_iw_i]\). Consequently
\[
                     \Phi_M(z)\le1+\frac{L b z}{1-Dz}\qquad(0\le Dz<1).       \tag{5}
\]
For a high-order prime word of distinct powers, least positive representatives have \(b=1\) and \(L\le n\) at every \(c\). If some such ordering gives \(hD\le2-\kappa\), the conclusions of (4) hold with \(O_\kappa(\ln(2+n))\) in place of its constant. In fact the overhead is at most \(2\ln(1+O_\kappa(nh))\). It is \(o(E)\) whenever \(E\to\infty\). This tests the actual cyclic ordering even when positive sums wrap. For a positive real radix the same induction applies directly to the ordinary weights with no modular lifts. On the full Laurent list of powers of \(e^H\) one has \(D=(1-e^{-H})^{-1}\). Thus at a Salem source \((e^H-1)^{-1}\le C_+\le (e^H-1)^{-1}+1\), using the native endpoint lower bound cited above. The sharper upper follows from summing the actual geometric series in (5).

There is an explicit limitation to imposing absence of positive zeros on the full prime word. At minus Lehmer's number, the positive representation theorem gives \(-1\) using distinct Laurent powers outside site zero. Adding the zeroth power and shifting produces a nonempty positive zero on a fixed shape with size \(s\) and width \(w\). Disjoint translates yield \(F_{0,n}(z)\ge(1+z^s)^{\lfloor n/w\rfloor}\) for every \(z>0\). This persists at the original prime word for every reduction, including high-order roots at a positive lower proportion of primes. It supplies a concrete cost in (2), while the ordering test (5) still permits positive modular zeros. [Positive representations with forbidden sites and high-order reductions](disjoint-nonzero-binary-representations-at-minus-lehmers-number.md)

The same shape limits **every** choice of scalar and positive lifts at those primes. Each of its translates has weight sum a positive multiple of \(p\). For least positive representatives, summing over all \(n-w+1\) translates counts each site at most \(s\) times, so \(D\ge(n-w+1)/s\) by evaluating at \(p\). For arbitrary positive lifts, each of the \(\lfloor n/w\rfloor\) disjoint translates contains a site of weight at least \(p/s\). All such sites lie between \(p/s\) and \(Lp\). Each dyadic interval in this range contains at most \(2D\) sites by the definition of \(D\). Hence
\[
             D\ge \frac{\lfloor n/w\rfloor}
                      {2(1+\lfloor\log_2(sL)\rfloor)}.                    \tag{6}
\]
At this fixed source \(E\gg_\lambda n\): select every \(k\)th site for an even \(k\) with \(\lambda^k>2\). The binary sums of these sites are distinct by the largest exponent and by full-partition lifting at the indicated primes. Adding the other independent sites can only decrease the collision probability. In particular, for every scalar and every lift system with \(\ln(2L)=o(E)\), (6) gives \(hD\to\infty\). Allowing subexponentially many lifted target values cannot produce the ordering hypothesis at this genuine high-order example. This statement concerns the sufficient test (5); it leaves open an estimate on the original skew mass by another method. At a hypothetical sequence of positive Salem numbers tending to one the same construction applies to their negatives, taking widths sufficiently large separately at each source.

For the ordering obstruction the shape may even have positive **integer coefficients**. Indeed every translate of \(\sum_j c_jT^j\) with \(c_j\ge0\) still forces \(\sum_j c_jw_{i+j}\ge p\), and the proof of (6) uses only \(s=\sum_j c_j\) and its width. At a fixed nonzero algebraic source such a polynomial annihilator exists precisely when its minimal polynomial \(P\) has no positive real root. Here is the sufficiency argument. Choose its sign to have positive leading coefficient, put \(d=\deg P\), and write \(P(T)=\sum_{k=0}^d p_k T^k\). The homogeneous specialization \(f(v)=\sum_k p_k v^k(1-v)^{d-k}\) is strictly positive on \([0,1]\), since \(P(0)\ne0\) and \(P(v/(1-v))>0\) in the interior. The coefficient at \(j\) of \((1+T)^{N-d}P(T)\) divided by \(\binom Nj\) is
\[
          \sum_{k=0}^d p_k\frac{(j)_k (N-j)_{d-k}}{(N)_d}
                         = f(j/N)+O_P(1/N)
\]
uniformly in \(0\le j\le N\), by expanding the falling factorials at fixed \(d\). For sufficiently large \(N\) all coefficients are positive integers after clearing denominators. Necessity follows by evaluation at a positive real conjugate. In particular **every** fixed algebraic source with no positive real conjugate obstructs these orderings along all of its prime words with \(E\to\infty\), when \(\ln(2L)=o(E)\). The coefficient test concerns (6) only. To obtain the lower bound on the actual positive binary dictionary one needs a shape with coefficients zero or one, as in the minus Lehmer example.
