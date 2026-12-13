# When the parity of a return determines the first changed bits

Let \(X=\sum_{i=0}^{N-1}B_i x^i\) be the actual endpoint of independent fair bits at a nonzero multiplier of an odd prime field. The following bounds also hold in a characteristic-zero field. A signed return is a nonzero polynomial \(W\) of degree below \(N\) with coefficients in \(\{-1,0,1\}\) and \(W(x)=0\). Identify its support with the vector \(\overline W\in\mathbb F_2^N\). For any binary linear code \(C\) containing all these supports and any \(S\in C\), let \(C_S\) be the space of codewords supported in \(S\). Then
\[
  2^N\Pr(X=X')-1
  \ \le\ \sum_{\substack{0\ne S\in C\\ |S|\ge D}}
                 2^{-\lvert S\rvert+\dim C_S},                         \tag{1}
\]
where \(X'\) is an independent copy and \(D\) is the minimum weight of any signed return, with \(D=\infty\) if there is none. The left side is the mean number of other input words in the same fiber as a uniform input, so it also upper bounds its probability of ambiguity.

For a fixed nonempty \(S\), flipping exactly \(S\) preserves the value of a fair word precisely when the independent fair signs induced on \(S\) give a return. Encode these sign assignments by binary bits. The difference of any two successful assignments as signed polynomials has all coefficients even. Dividing by two gives a signed polynomial, still zero at \(x\), whose support is the disagreement set. Thus all successful sign assignments lie in a translate of \(C_S\), which proves (1). This uses cancellation of two in the original field. The sign assignments on \(S\) need not themselves form an affine space.

## Separated nonzero coefficients modulo two

Write \(N=d+k\), \(k\ge1\). Suppose there is a binary polynomial
\[
             P_2(T)=\sum_{j=1}^t T^{a_j},\qquad
              0=a_1<\cdots<a_t=d ,
\]
that divides every \(\overline W\) of the original list. If the successive gaps are at least \(k\), each support consists of identical copies of a subset \(J\subseteq[0,k)\) at the \(t\) locations \(a_j+[0,k)\). Indeed its quotient by \(P_2\) has degree below \(k\), and these copies do not overlap. For the full code of these multiples, \(C_S\) has dimension precisely \(|J|\). It follows directly at the chosen prime that
\[
   2^N\Pr(X=X')-1
       \le \sum_{l\ge \lceil D/t\rceil}^{k}
                     \binom{k}{l}2^{-(t-1)l}
       \le (1+2^{1-t})^k-1.                                          \tag{2}
\]
The sum is zero if \(D=\infty\). In particular the fraction of fair tapes having any competing tape tends to zero whenever \(k2^{-t}\to0\). This can operate beyond the range \(k<D\) of the [general first-basis recovery estimate](../../solved-conjectures/research/lehmer-mahler-measure/recovering-random-binary-words-from-an-algebraic-unit.md#fair-words-just-beyond-the-degree). It requires that the indicated parity information hold for every return on the actual \(d+k\) sites.

## One orientation for the first changed column

Assume the successive gaps are at least \(2k-1\). Suppose a monic \(P\in\mathbb Z[T]\) of degree \(d\), with reduction \(P_2\) modulo two, divides all original signed returns **over \(\mathbb Z[T]\)**. This holds natively for a monic minimal polynomial of degree \(d\); a finite-prime condition is given below. The polynomial need not be supplied as a signed return. If returns exist, let \(h\) be the minimum width of their nonempty subsets \(J\) in \([0,k)\), where width is the largest index minus the smallest plus one, and put \(b=k-h+1\). If there is no return put \(b=0\). In particular when there is a return, \(h\ge\lceil D/t\rceil\).

For \(a>0\), let \(H_a(X)\) be Rényi entropy in nats, with its Shannon and support limits at \(a=1,0\). For every \(0\le a\le\infty\),
\[
 \begin{split}
  0\le N\ln2-H_a(X)&\le b\,L_a(t),\\
  L_a(t)&=\frac{\ln[1+2^{1-t}(2^{a-1}-1)]}{a-1}\quad(0<a<\infty,\ a\ne1),\\
  L_0(t)&=-\ln(1-2^{-t}),\qquad
  L_1(t)=2^{1-t}\ln2,\qquad L_\infty(t)=\ln2 .                       \tag{3}
 \end{split}
\]
For example the original support has at least \(2^N(1-2^{-t})^b\) points. The stronger hypothesis yields a bound simultaneously on the entire range of entropies and charges only columns at which a first disagreement is possible.

To prove this, write any signed return as \(W=\sum_{j=1}^t T^{a_j}W_j\), where the polynomials \(W_j\) have degree below \(k\) and identical nonempty supports modulo two. For another return \(V\), the polynomial \(WV_t-VW_t\) is divisible by \(P\). Its last packet cancels. The remaining degree is at most \(a_{t-1}+2k-2<d\), so it vanishes identically. The remaining packets are on disjoint intervals, which gives
\[
                      W_j V_t=V_j W_t\qquad(1\le j\le t).
\]
In particular the rational functions \(W_j/W_t\) are the same for every return. Their values at zero after removing the initial monomials are all in \(\{1,-1\}\), since the supports in all packets coincide. At the first nonzero column of any return its vector of \(t\) signs must therefore be one fixed vector or its negative.

Consider the tree of binary words within a single endpoint fiber. Digits outside all packets are fixed in that fiber. Read the \(t\) digits at \(a_1+i,\ldots,a_t+i\) as one symbol, in increasing \(i\). At any prefix, two distinct next symbols must be complements, since they differ at the first nonzero column in a return. Moreover they must be the one complementary pair specified by the fixed sign vector, universally over all prefixes and endpoints. At columns \(i>b-1\), branching is impossible because a return starting there would have slot width less than \(h\). Write \(K(z)\) for the number of visits of a full tape \(z\) to the special complementary pair in the first \(b\) columns. Every fiber \(F\) satisfies
\[
                       \sum_{z\in F}2^{-K(z)}\le1 .
\]
At a branching node both children cost \(1/2\). At any other node at most one child is possible. Induction from the leaves proves the inequality.

For \(a>1\), Hölder now gives \(|F|^a\le\sum_{z\in F}2^{(a-1)K(z)}\). For \(0<a<1\), Hölder on the powers \(2^{-(1-a)K(z)}\) gives the reverse inequality; the case \(a=0\) follows from the displayed fiber bound itself. Under the unrestricted fair law \(K\) is exactly binomial with parameters \(b,2^{1-t}\). Summing over fibers and using continuity at \(a=1,\infty\) proves (3). In the absence of returns the input is recovered and (3) holds directly.

The same conclusion at a prime follows without a native lift if the hypotheses for (2) hold and no nonzero integer polynomial of degree at most \(a_{t-1}+2k-2\) whose coefficients have magnitude at most \(2k\) vanishes at \(x\). This suffices to force each packet eliminant to vanish identically, by its degree and coefficient bounds.

## Attainment at logarithmic prime widths

The estimates can reflect a real loss at arbitrarily large widths. If \(P=\sum_j c_jT^{a_j}\) has \(c_j\in\{-1,1\}\), has degree \(d\), and its multiples give exactly the native relations, any multiple of width \(d+k\) has the form \(P V\) with \(\deg V<k\). When the packet gaps are at least \(k\), its coefficients are signed exactly when \(V\) is signed. The columns of width \(t\) can then be considered separately. In each one exactly one pair of complementary binary patterns gives the same value, and all other patterns are distinct. Globally there are no other identifications. Thus \(b=k\) and equality holds in (3) for **every** \(a\), and in (2), even with only \(k\)-separation. In particular the ambiguity probability itself is \(1-(1-2^{1-t})^k\).

Here is an explicit family realizing these conclusions for actual high-order multipliers and prefixes of length comparable to \(\ln p\). Fix \(t=2^a\ge4\). Set \(Q_t(T)=T^{t-1}-\sum_{i=0}^{t-2}T^i\). For every power of two \(\ell\), the polynomial \(P_\ell=Q_t(T^\ell)\) is irreducible over \(\mathbb Q\): after translation \(T\mapsto T+1\) its reduction modulo two is \(T^{(t-1)\ell}\) and its constant term is \(2-t\equiv2\bmod4\), so Eisenstein applies. Let \(\beta\in(1,2)\) be the real root of \(Q_t\). It has \(\ln M(Q_t)=\ln\beta<\ln2\). Indeed \((T-1)Q_t(T)=T^{t-1}(T-2)+1\); on radii \(r\) just above 1, \(r^{t-1}(2-r)>1\), so Rouché leaves exactly one root outside the circle. No unit root other than 1 is possible in the product, since \(|z|=1\) and \(|2-z|=1\) imply \(z=1\). The bracket \(Q_t(1)<0<Q_t(2)\) gives the asserted exterior root.

In a large dyad \((X,2X]\), choose the largest power of two \(\ell\) with \(t\ell\le(\ln X)/(2\ln 3)\), and take all \(1\le k\le\ell\). Thus \(d=(t-1)\ell\) and \(N=d+k\) are comparable to the natural binary width. On a positive proportion of primes in every sufficiently large dyad, some \(y\in\mathbb F_p\) reducing \(\beta\) is a square and \(p\equiv3\bmod4\). Use the complex-conjugation class in the fixed normal closure containing the real \(\sqrt\beta\) and \(i\). Frobenius in this class fixes a suitable conjugate of \(\sqrt\beta\) while acting nontrivially on \(i\). Hence \(y\) has an \(\ell\)-th root \(x\) in \(\mathbb F_p\). The [fixed-source norm and shifted-prime sieve](../../solved-conjectures/research/lehmer-mahler-measure/when-periodic-signs-detect-dense-zero-subsets-of-geometric-powers.md) permits requiring \(\operatorname{ord}_p(y)>\sqrt p\) after discarding a density-zero set, so \(x\) also exceeds this order.

The native partition on the first \(t\ell\) sites transfers simultaneously for every such reduction outside a further \(o(X/\ln X)\) primes. There are at most \(3^{t\ell}\le\sqrt X\) signed differences. At a root of \(P_\ell\), a nonzero native difference has nonzero integral norm of log magnitude at most \(d\ln(t\ell)+t\ell\ln\beta=O_t(\ln X\ln\ln X)\), since \(M(P_\ell)=\beta\). It can exclude at most \(O_t(\ln\ln X)\) dyadic primes, uniformly over its reductions. The values of \(\ell\) depend only on the dyad. This proves the full measured entropy profile and the stated ambiguity probability for all these \(k\) on a positive dyadic proportion of primes where \(x\) has order greater than \(\sqrt p\). The explicit sources have bounded positive log Mahler measure; no height-gap conclusion is claimed here.

## An inverse bound using all the parity information sets at the prime

The sets of coordinates that determine a parity mask also give a bound when the masks have overlapping supports or there is no supplied polynomial. For any code \(C\) as in (1) with \(r=\dim C>0\), put
\[
       \rho=\min_{0\ne V\le C}\frac{|\operatorname{supp} V|}{\dim V},
       \qquad
       \operatorname{supp} V=\bigcup_{v\in V}\operatorname{supp}v .
\]
Let \(\mu\) be the actual fair endpoint law. At every odd prime and every integer \(q\ge2\),
\[
           2^{(q-1)N}\sum_y\mu(y)^q
                \ \le\ \left[1+(2^{q-1}-1)2^{1-\rho}\right]^r.       \tag{4}
\]
For \(C=0\) the endpoint determines the full input. The proof only uses injectivity of multiplication by two on the original additive group, so signs and arbitrary fixed coefficients can also be used in the original list with fair binary digits. Among the codes containing the supports one may use their span itself.

An information set is a set \(I\) of \(r\) coordinates on which the projection of \(C\) is bijective. The maximum total weight of a fractional packing of information sets, with nonnegative weights \(\lambda_I\) and \(\sum_{I\ni i}\lambda_I\le1\) at each coordinate, is \(\rho\). Every information set meets the support of \(V\) at least \(\dim V\) times, giving the upper bound. For the converse give each coordinate a dual cost \(c_i\ge0\). A basis of the coordinate functionals formed greedily in order of increasing cost has weight
\[
      \min_I\sum_{i\in I}c_i
        =\int_0^\infty [r-\operatorname{rank}\{i:c_i<t\}]\,dt .
\]
The subcode vanishing on the coordinates of cost below \(t\) has dimension equal to this integrand. Its support is contained in the coordinates of cost at least \(t\), so integrating their number gives \(\sum_i c_i\ge\rho\min_I\sum_{i\in I}c_i\). Finite linear programming duality gives the matching fractional packing.

Given a uniform reference tape \(Z\), let \(f(Z)\) be its fiber size. Then the left side of (4) is \(\mathbb E f(Z)^{q-1}\). Enumerate ordered tuples \(v_1,\ldots,v_{q-1}\in C\) of possible masks of competing tapes, including repetitions and the zero mask. Put \(D_0=\bigcup_j\operatorname{supp}v_j\). If two assignments of the reference bits on \(D_0\) both make these flips preserve the endpoint, their difference mask \(w\) satisfies \(w\odot v_j\in C\) for every \(j\), where \(\odot\) is coordinatewise multiplication. This is the same division by two as in (1), applied to each corresponding pair of signed returns. For any information set \(I\), the restriction of \(w\) to \(I\cap D_0\) determines all the products \(w\odot v_j\) and hence determines \(w\) on \(D_0\). The joint success probability for this mask tuple is therefore at most \(2^{-|D_0|+\min_I |I\cap D_0|}\). By the packing constraints the latter is at most
\[
           \prod_I 2^{-\lambda_I(1-1/\rho)|I\cap D_0|}.
\]
Indeed \(\sum_I\lambda_I |I\cap D_0|\le |D_0|\) and its weighted mean, divided by \(\rho\), is at least the minimum. Apply Hölder over the mask tuples with weights \(\lambda_I/\rho\). On each \(I\) the \(q-1\) mask restrictions range independently over all binary strings of length \(r\). The sum of \(2^{-(\rho-1)|I\cap D_0|}\) over those tuples is exactly the right side of (4). This proves the assertion also at \(\rho=1\).

In particular if the observed collision deficit is \(\Delta_2=N\ln2-H_2(X)>0\), there is a nonzero parity subcode \(V\) with
\[
             |\operatorname{supp} V|\le
               \dim V\,[1-\log_2(\exp(\Delta_2/r)-1)].                \tag{5}
\]
For example a deficit of order \(r\) forces a subspace of parity masks on \(O(\dim V)\) physical coordinates, even when \(r=o(N)\). For the full code \(P_2\,\mathbb F_2[T]_{<k}\), a witness \(V\) of dimension \(j\) additionally contains a multiple \(P_2 U\ne0\) with \(\deg U\le k-j\): eliminate the highest \(j-1\) quotient coordinates. Thus the small union in (5) supports a multiple already at width \(d+k-j+1\). This is a statement about the parity code. The individual members of the subspace need not admit compatible signings at the prime.

When the code has \(t\) copies as in (2), \(\rho=t\), and (4) gives the bound from (3) with \(b=k\), sharp on the signed examples, for every integer \(q\ge2\), using only the \(k\)-separation and the parity condition at the prime. More generally \(t\) disjoint information sets are sufficient, even if their coding matrices differ. In the regime \(r\,2^{1-\rho}\to0\) there is also a sharp first-order bound on the fraction of missing endpoints:
\[
            1-\frac{|\operatorname{supp}\mu|}{2^N}
                \ \le\ \tfrac12[(1+2^{1-\rho})^r-1]
                = (1+o(1))r\,2^{-\rho}.                               \tag{6}
\]
Indeed \(1-1/f\le(f-1)/2\) at integral \(f\ge1\); average this at the fair input and use (4) for \(q=2\). The separated signed examples give equality to first order. All estimates in (4)–(6) concern the original endpoint with no change of digits, dilation or scalar.

## One mask keeps the observed collision loss

There is a stronger inverse stated entirely in terms of actual collisions. For a set \(T\) of sites let \(\Delta(T)=|T|\ln2-H_2(X_T)\), where \(X_T\) uses the fair bits of \(T\) alone. Write \(\Delta=\Delta([0,N))\) and let \(r\) be the rank of any code containing all the signed-return supports. For each \(0<\tau\le1/2\) there is a single mask \(T\) satisfying
\[
        |T|\le\frac{2r-\Delta/\ln2}{\tau},\qquad
        \Delta(T)\ge\Delta-r h_2(\tau),                                \tag{7}
\]
where \(h_2(\tau)=-\tau\ln\tau-(1-\tau)\ln(1-\tau)\) is in nats. In particular, if \(\Delta\ge\delta r>0\), then a mask of size \(O_{\delta,\epsilon}(r)\) retains at least \((1-\epsilon)\Delta\) of the original deficit, for any \(0<\epsilon<1\). Its largest fiber contains at least \(\exp((1-\epsilon)\Delta)\) actual words, since its mean fiber size at a fair input is \(\exp(\Delta(T))\). The differences from one tape in that fiber give at least \((1-\epsilon)\Delta/\ln2\) linearly independent **genuine signed-return supports** inside the same \(T\). For a parity divisor of degree \(d\) at \(N=d+k\) one has \(r\le k\) for the span of the actual supports. Thus a loss of order \(k\) just beyond that degree can be found on \(O(k)\) sites. These need not lie close together: in the examples above every interval of \(d\) sites is injective, including at the indicated prime inside the faithful window.

To prove (7), draw two independent fair tapes conditioned on having the same endpoint, and denote their XOR by \(L\in C\). If \(p_S\) is the probability that a fair word is preserved by flipping exactly \(S\), then \(\Pr(L=S)=e^{-\Delta}p_S\). Formula (1)'s proof gives \(p_S\le2^{r-|S|}\), also for \(S=0\). Hence
\[
         r\ln2\ge H(L)=\Delta-\mathbb E\ln p_L
                  \ge\Delta+(\mathbb E|L|-r)\ln2.
\]
For \(p_i=\Pr(L_i=1)\), let \(T\) consist of the sites with \(p_i>\tau\). The bound on \(\mathbb E|L|=\sum_i p_i\) proves the cardinality estimate.

The restrictions to \(C\) of the coordinate functionals outside \(T\) are spanned by at most \(r\) of those same functionals. The corresponding \(r\) or fewer marginal bits therefore determine every bit outside \(T\), and entropy subadditivity gives \(H(L_{T^c})\le r h_2(\tau)\). The largest atom of \(L_{T^c}\) occurs at zero. Indeed, given the shared endpoint, the two tapes are independent with identical conditional laws. Their projected XOR is an autocorrelation on the binary cube, which is maximal at zero by Cauchy–Schwarz; the same remains true after averaging over the shared endpoint. Finally
\[
          \Pr(L_{T^c}=0)=
          \frac{2^{-|T^c|}\Pr(X_T=X_T')}{\Pr(X=X')}
          =\exp(\Delta(T)-\Delta).
\]
Taking logarithms and using the entropy bound proves (7). In particular the mask \(T\) can be selected from the one-site deletion measurements alone:
\[
        p_i=1-\exp\{\Delta([0,N)\setminus\{i\})-\Delta\}.
\]
No parity-code subspace in (5) has to be lifted to genuine signed returns to apply this conclusion.

## An injective first block alone cannot localize the loss

Take \(x=2\) and primes \(5\cdot2^b/4<p<3\cdot2^b/2\). Fix any integer function \(1\le k=k(b)=o(b)\). At \(N=b+k\), the first \(b\) bits are injective and the full support is \(\mathbb F_p\). The support deficit is \(k\ln2-O(1)\). The collision deficit satisfies
\[
       k\ln2-\ln(3/2)\le \Delta([0,N))\le k\ln2+O(1).
\]
Indeed the ordinary integer sums enumerate \([0,2^N)\) exactly once. The reduced fiber sizes are the two nearest integers to \(2^N/p\). Its mean size at a fair tape is between \(2^N/p\) and \(1+2^N/p\). When \(k=1\) it is exactly \(3-p/2^b\), giving a loss of at least \(\ln(3/2)\).

Nevertheless, outside \(o(2^b/b)\) primes in each specified interval, **every** mask of at most \(b/5\) of the \(N\) sites is injective. No nonzero signed polynomial can vanish at the integer 2, by its largest monomial. Its absolute value there is below \(2^{b+k}\), so it has at most \(O(1)\) distinct prime divisors in the interval. There are at most
\[
    \sum_{i\le b/5}\binom{b+k}{i}2^i
       \le \exp\big((h_2(1/5)+(\ln2)/5+o(1))b\big)
       =o(2^b/b)
\]
signed polynomials to test. The same prime-norm and shifted-prime estimates used above, applied to the integer 2, permit also requiring \(\operatorname{ord}_p(2)>\sqrt p\) outside \(o(2^b/b)\) primes. These intervals each contain a number of primes comparable to \(2^b/b\) by the prime number theorem. Thus \(k\) extra physical sites can create loss of order \(k\), while any mask retaining even a positive loss must have more than \(b/5\) sites.

In fact the parity rank at \(N=b+1\) equals \(b\). Every nonzero collision mask is the bitwise XOR of the length-\((b+1)\) expansions of \(u,u+p\) without overflow. Write \(p_i\) for the digits of \(p\) and \(c_i\) for the carries into digit \(i\), with \(c_0=0\). The mask has entries \(p_i\mathbin{\mathrm{XOR}}c_i\). Its first and last entries are one, since \(p_0=p_b=1\) and no overflow requires \(c_b=0\). For each \(1\le j<b\), two feasible carry sequences can differ at \(j\) alone. When \(c_i=p_i\), its next value is forced to \(p_i\); otherwise the corresponding bit of \(u\) can set \(c_{i+1}\) arbitrarily. The first step can choose either carry, and a carry can always be maintained. Arrange \(c_{j-1}=1-p_{j-1}\), using \(c_0=0\) for \(j=1\), choose either \(c_j\) and then set \(c_{j+1}=p_j\) in both paths. If \(j<b-1\), maintain this value through bit \(b-1\), where \(p_{b-1}=0\) permits a reset to \(c_b=0\). If \(j=b-1\), coalescence already sets \(c_b=0\). Choose the top input bit zero in both cases. The two masks differ by the single standard vector \(e_j\), which therefore lies in their span. These \(b-1\) vectors together with any nonzero collision mask give dimension \(b\), and equality of the first and last entries gives the reverse inequality. This example explains why the rank in (7) cannot generally be replaced by the number of sites added beyond an injective first block at a prime. It concerns full supports that have reached the size of the field.
