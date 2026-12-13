# The endpoint entropy at every Rényi order for rare binary digits

Let \(q=Ch\) and let \(\mu\) be the law of the first \(n\) powers of a real base of absolute value \(e^{\pm h}\), selected independently with probability \(q\). For every fixed real \(a>1\), put \(H_a(\mu)=-(a-1)^{-1}\ln\sum_y\mu(y)^a\). Write \(B=\tfrac12\ln(1/h)\). At all sufficiently small \(h>0\),
\[
 \frac{H_a(\mu)}{nh}\ge
         \min\!\left(1,\frac{aC}{a-1}\right)
          -O\!\left(\frac{\ln(2+B)}{B}+\frac{B}{nh}\right).              \tag{1}
\]
Constants may depend on \(a\) and a compact subinterval of \((0,\infty)\) containing \(C\). The bound also applies to an algebraic source with such a real conjugate, since evaluation at that conjugate preserves endpoint equalities.

At a Salem source \(\alpha=e^h\) of degree \(d\) the matching upper bound is
\[
 \frac{H_a(\mu)}{nh}\le
        \min\!\left(1,\frac{aC}{a-1}\right)
          +O\!\left(h+\frac{d\ln(2n)}{nh}\right).                      \tag{2}
\]
Thus if \(h\to0\), \(B=o(nh)\), and \(d\ln(2n)=o(nh)\), the normalized entropy has the displayed limit, including at \(C=(a-1)/a\). Taking width to infinity first at each source gives the same small-\(h\) conclusion. Existence of Salem numbers approaching one is open. The real inequality (1) needs no algebraicity. For integer \(a\) it bounds the probability that \(a\) independent endpoints all agree. It extends the [two-word block estimate](where-the-first-extensive-zeros-appear-at-a-small-salem-number.md#the-block-estimate-at-one-real-embedding).

## One block of positive digits

Take \(m=2\lceil B/(2h)\rceil\), \(A=e^{mh}\), and \(\epsilon=1/A\). Thus \(B\le mh<B+2h\) and \(h\le\epsilon\) at small \(h\). Start with \(Y=\sum_{i\in L}X_i w_i\), where \(w_i=e^{-ih}\), \(X_i\) are independent Bernoulli variables of bias \(q\), and \(L\subset[1,m]\) is either the whole integer interval or one parity class. Write \(r=1\) or \(2\) for its stride. For \(\epsilon\le t\le1\), the event \(Y\le t\) forces at least \(\ln(1/t)/(rh)-2\) specified zeros, so its probability is \(O(t^{C/r})\). At every fixed \(D>0\), \(\mathbb E e^{DY}=O_{C,D}(1)\), by summing \(q(e^{D w_i}-1)\ll_{C,D} h w_i\).

For \(I=[x,x+\epsilon]\) with \(x>0\), weighting the event by the value of its occupied digits gives
\[
 x\Pr(Y\in I)
 \le \frac{q}{1-q}\mathbb E\!\sum_i w_i
                 {\bf1}_{\{X_i=0,\,Y+w_i\in I\}}
 \le O_C(\epsilon)\Pr(x-1\le Y\le x+\epsilon).                        \tag{3}
\]
The first inequality uses independence to replace each occupied digit by a vacant one. For the second, all the possible \(w_i\) lie in \(I-Y\); the intervals \([e^{-rh}w_i,w_i]\) have disjoint interiors and lie in an interval of length at most \(\epsilon+rh\). This bounds the sum of their weights by \((\epsilon+rh)/(1-e^{-rh})\), before multiplying by the odds. No estimate here depends on the degree of a source.

Let \(p_j=\Pr(\lfloor AY\rfloor=j)\). The zeroth mass is \(O(A^{-C/r})\). For \(1\le j\le A\), (3) gives \(p_j\ll A^{-C/r} j^{C/r-1}\), using the trivial probability bound when \((j+1)/A>1\). For \(j>A\) the exponential moment and (3) give \(p_j\ll_D A^{-1}e^{-Dj/A}\). Hence for any fixed \(b>1\),
\[
 \left\|\big(e^{|j|/A}p_j\big)_j\right\|_{\ell^b}
      \le K_b(1+B)^{1/b} A^{-\min(C/r,\,1-1/b)}.                     \tag{4}
\]
For the middle range, summing powers of \(j\) costs at most \(O(1+B)\max(1,A^{1+b(C/r-1)})\). This includes the borderline and is uniform for \(C\) in a fixed compact interval.

Reverse the physical order and multiply every endpoint by a common nonzero scalar if necessary, so the sites of one complete block have weights \(e^{-ih}\) or \((-1)^i e^{-ih}\), \(1\le i\le m\). In the first case (4) with \(b=a,r=1\) bounds the block. In the second case write its sum \(S\) as the difference of its two independent positive parity sums. Take \(b=2a/(a+1)>1\) in (4) on each parity. The histogram of the difference is bounded by the sum of two adjacent shifts of the convolution of the first histogram and the reflection of the second: the two fractional parts change the integer by zero or minus one. The exponential weights obey the triangle inequality in this bound up to \(e^{1/A}\). Young's inequality \(1+1/a=2/b\) proves, in either case, for \(u_j=\Pr(\lfloor AS\rfloor=j)\),
\[
           \left\|\big(e^{|j|/A}u_j\big)_j\right\|_{\ell^a}
            \le K_a(1+B)^2 A^{-\min(C,\,1-1/a)}.                       \tag{5}
\]

## Transfer with a bounded overlap cost

Let \(T\) be any real random variable independent of \(S\). Write \(p_z=\Pr(\lfloor T\rfloor=z)\), and \(v_{l|z}=\Pr(\lfloor A(T+S)\rfloor=l\mid\lfloor T\rfloor=z)\) on cells of positive mass. For a fixed value \(T\in[z,z+1)\), shifting \(AS\) by \(AT\) bounds each outgoing histogram cell by the sum of two adjacent original cells. For each of these cells \(j\), \(|l/A-z|\le |j|/A+1+2/A\). The triangle inequality in \(\ell^a\), followed by averaging over \(T\) in the parent cell, gives
\[
   \left\|\big(e^{|l/A-z|}v_{l|z}\big)_l\right\|_a
           \le 2e^3\left\|\big(e^{|j|/A}u_j\big)_j\right\|_a.
\]
For each \(l\), Hölder bounds \((\sum_z p_z v_{l|z})^a\) by
\[
 \left(\sum_z e^{-a|l/A-z|/(a-1)}\right)^{a-1}
                       \sum_z p_z^a e^{a|l/A-z|}v_{l|z}^a .
\]
The prefactor is bounded independently of \(l\) and \(A\). Summing in \(l\) yields a contraction of the parent histogram \(\ell^a\)-norm by the factor on the right of (5), times a constant depending only on \(a\).

Iterate \(T\mapsto A(T+S)\) from zero, using independent blocks. After \(k=\lfloor n/m\rfloor\) iterations, up to a common scalar and reversing the block order, the variable is the actual complete-block word; the even block width retains the common sign in the alternating case. Exact point probabilities have \(\ell^a\)-norm at most that of their unit-cell histogram. Further independent digits cannot increase this norm by convexity. Taking logarithms in (5), using \(k\ln A\ge nh-(B+2h)\), proves (1).

## Matching and transfer to the prime

Every binary endpoint law assigns at least \((1-q)^n\) to the empty endpoint, giving \(H_a\le-[an/(a-1)]\ln(1-q)\). A Salem word has at most \((K n)^d e^{(n-1)h}\) endpoints by the archimedean boxes and separation of algebraic integers using their nonzero norm. The logarithm of this support also bounds \(H_a\) above, proving (2) with an absolute box constant. [Native support and prime-width estimate](where-the-first-extensive-zeros-appear-at-a-small-salem-number.md#matching-pressure-and-original-prime-widths)

At the original width \(n=\lceil\log_2p\rceil\), any prime reduction preserving the binary endpoint partition preserves the complete biased law up to relabeling, for *all* real orders at once. The sufficient norm inequality is \(d\ln n+(n-1)h<\ln p\) at a Salem source, since only differences of ordinary binary words need to lift. More generally if at most \(J\) native endpoints merge at each modular endpoint, the loss of \(H_a\) lies in \([0,\ln J]\), by power convexity and Hölder on each fiber. Thus (1) loses at most \(\ln J/(nh)\) after normalization. [Fiber bound at a slow prime](reading-the-two-lines-of-zeros-without-exact-lifting-at-the-prime.md#how-much-merging-prime-endpoints-can-change-the-real-polynomial)

In particular let \(v\to0\) be the ordinary fair collision exponent per site at an actual prime word of order greater than \(\sqrt p\). Suppose its marked source from the cited fiber theorem has a real conjugate of absolute value \(e^{\pm h}\), with \(h/v\to1\). Then \(\ln J=o(nh)\), and the every-prime rank lower bound gives \(nh/B\to\infty\). For \(q=Ch\) the lower limit in (1) applies to the measured word. If \(a\ge2\), the corresponding upper limit is the same even with extra modular returns: the measured \(H_a(q)\le H_2(q)\le H_2(1/2)=nv\). The last inequality follows by increasing the digit bias to one half in the nonnegative squared characteristic factors. The empty-word bound still applies. For \(1<a<2\) the empty word gives matching on the branch \(aC/(a-1)\le1\); on the other branch a measured support bound \(\ln|S_n(x)|\le(1+o(1))nh\) suffices, as does the native Salem-volume regime in (2).

## Arbitrary directions in a fixed-dimensional space

In fact (1) holds for every prescribed list of vectors of lengths \(e^{-ih}\), \(1\le i\le n\), in a fixed-dimensional real normed space, with an additional constant depending only on the dimension \(l\). The directions may change at every site and width. This covers a complex algebraic conjugate of absolute value \(e^{\pm h}\) and arbitrary site signings. For (2) at a signed Salem list its full binary support is a translate of the unsigned support by complementing the digits at negative sites. The all-zero input still gives its own lower mass, so the upper entropy bounds remain valid for every signing.

Here are the details replacing the positive estimate (4). Use an Auerbach basis in finite dimension, so the sup norm of the coordinates is at most the given norm and the given norm is at most \(l\) times that sup norm. Such a basis is obtained by maximizing the absolute determinant of \(l\) vectors from the unit ball; its coordinate functionals have dual norm one by replacement of each column. Take a block of length \(m\) as before, with independent digits \(X_i\) and vectors \(v_i\) of norm \(e^{-ih}\). We histogram \(AS\), where \(S=\sum X_iv_i\), in unit coordinate cubes and weight a cell \(j\in\mathbb Z^l\) by \(e^{\|j\|_\infty/A}\).

The [second occupied position argument](how-often-sparse-binary-digits-can-hit-one-target-with-arbitrary-signs.md#the-first-occupied-site-after-the-later-digits-are-given) gives an estimate for every finite-order histogram. The cases of at most one occupied site contribute at most \(O_C((1+B)A^{-C})\) to its weighted \(\ell^a\) norm by their entire mass. Otherwise fix the second occupied site \(k\) and condition on the later digits. For each possible first site \(i<k\) the contribution through position \(k\) has weight \(q^2(1-q)^{k-2}\). Before this common factor, the histogram of those first-site choices has total mass \(k-1\), with at most \(1+l\epsilon e^{kh}/h\) choices in any one cell. Indeed the lengths of first-site vectors in a common translated cube differ by at most \(l\epsilon\), and neighboring eligible lengths are separated by at least \(h e^{-kh}\). The weighted norm is bounded by
\[
   K_l e^{\|\sum_{j>k}X_jv_j\|}
       (k-1)^{1/a}(1+l\epsilon e^{kh}/h)^{1-1/a}.
\]
This is the elementary \(\ell^1\)-\(\ell^\infty\) bound on the integer counts; the first two vector norms are at most one each. The exponential prefactor has bounded expectation by the same independent positive scalar domination as before. Multiply by the common probability and sum over \(2\le k\le m\) by the triangle inequality. With \(u=1-1/a\), \(\epsilon\ge h\) and \(q=Ch\), the remaining sum is at most
\[
 K_{a,l,C}(1+B)^{1/a}h\epsilon^u
                      \sum_{k\le m}e^{(u-C)kh}
 \ \le\ K'_{a,l,C}(1+B)^2 A^{-\min(C,u)}.
\]
Together with the small-count cases this is (5) for the vector histogram, uniformly in the directions.

For transfer use the same weighted argument in \(\mathbb Z^l\). A shifted unit cube meets at most \(2^l\) cells of the original grid up to a harmless consistent half-open boundary convention, and \(\sum_{z\in\mathbb Z^l}e^{-a\|l'/A-z\|_\infty/(a-1)}\) is bounded uniformly in \(l'\) and \(A\) at fixed dimension. Each block can use its own directions; the single-block norm bound is uniform. Iteration therefore proves (1) unchanged. Rotation and reversal do not affect the required geometric magnitudes at a complex conjugate. This lower bound reads one modulus; a pair of nonreal conjugates contributes twice its positive log modulus to the total Mahler measure, so one-modulus control need not give the Salem matching bound.

## Simultaneous control of all Rényi orders

Define \(F_C(a)=1\) for \(0\le a\le1\), \(F_C(a)=\min(1,aC/(a-1))\) for \(1<a<\infty\), and \(F_C(\infty)=\min(1,C)\). Use log support size at order zero, Shannon entropy at one, and minus the log of the largest atom at infinity. The lower bound (1) holds with \(F_C(a)\) **simultaneously for every \(0\le a\le\infty\)**. Its error constant depends only on a compact range \(0<C_0\le C\le C_1\) and the dimension of the vectors. Indeed, for \(a\ge1+\delta\) the powers \(1/a\) and \(u=1-1/a\) in the second-occupied-site proof lie in \([0,1]\). Its exponential sum is bounded by \(m\max(1,A^{u-C})\), uniformly even at \(u=C\). The parent overlap costs at most the \(\ell^1\)-norm of the exponential kernel, and converting the resulting norm to entropy costs at most \((1+\delta)/\delta\). Passing to infinity at each finite width gives the endpoint. Choose \(\delta>0\) small enough that \((1+\delta)C_0/\delta\ge1\). Monotonicity of Rényi entropy then gives the same lower bound throughout \([0,1+\delta]\), where \(F_C=1\).

At a Salem source the upper bound (2) is simultaneous as well, including for arbitrary site signs. The support bound pays the whole range where \(F_C=1\). On the remaining range, the empty-word bound has coefficient \(a/(a-1)\le1/C\), so replacing \(-\ln(1-Ch)\) by \(Ch\) costs only \(O_{C_1}(h^2)\) per site. Thus the Salem limit above is uniform over all orders, even for orders chosen after the source, width and signing are known. A projection with maximal fiber size \(J\) costs at most \(\ln J\) at every order, including \(a=0,1,\infty\), by the support ratio, conditional Shannon entropy and the peak bound respectively. For \(0<a<1\), concavity bounds the sum of the \(a\)-powers of the masses inside each fiber by \(J^{1-a}\) times its total mass to the power \(a\). Consequently a softly projected law inherits the simultaneous lower bound, with the same support or fair-collision hypotheses for matching stated above.
