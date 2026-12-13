# How sparse power sums amplify the last part of binary support growth

For a prime \(p\), a nonzero \(x\in\mathbb F_p\), and an integer \(b\ge1\), write \(A=S_b(x)\) for the binary sums on the first \(b\) powers, \(a=|A|\), and \(d\) for the largest number of those positions with distinct binary subset sums. Put
\[
 D=\ln(p/a),\qquad \Delta_b=p/a-1,\qquad v=\ln(|S_{2b}(x)|/a).
\]
All bounds below hold at the indicated prime and multiplier, including repeated powers. There are absolute positive constants \(c,C\) such that
\[
  0<D\le cd\quad\Longrightarrow\quad
  v\ \ge\ \frac{cD}{\ln\bigl(2+D/\ln(2+d/D)\bigr)},\qquad
  S_{\lceil Cb(1+D/\ln(2+d/D))\rceil}(x)=\mathbb F_p .                \tag{1}
\]
In particular \(v\gg_L D\) and full coverage takes \(O_L(b)\) sites whenever \(D\le L\ln(2+d)\), for each fixed \(L>0\) as \(d\to\infty\). At the binary width \(b=\lceil\log_2p\rceil\), under \(D=o(b)\) the elementary Sauer bound \(a\le\sum_{j\le d}\binom bj\) gives \(d\gg b\). Thus (1) applies there with \(b\) in place of \(d\) inside the logarithm. For example a deficit \(D\asymp\ln b\,(\ln\ln b)^L\), \(L>0\) fixed, gives a gain \(\gg_L D/\ln\ln\ln b\). The earlier all-width result gave a term \(D/\ln(2+D)\). Its degree and Mahler alternatives remain relevant farther from full support. [Earlier local gain and binary-box chaining](what-one-slow-doubling-determines-about-all-binary-collisions.md) · [Sauer bound for the actual sites](../../solved-conjectures/research/lehmer-mahler-measure/growth-between-consecutive-layers-of-prime-cycle-subset-sums.md)

## The slope average at one prime

Let \(A_1,A_2\) be any nonempty prime-field subsets, put \(\delta_i=p/|A_i|-1\), and let \(Q\) be a set of \(N>0\) distinct nonzero scalars. There is \(z\in Q\) with
\[
                  p/|A_1+zA_2|-1\le \delta_1\delta_2/N.               \tag{2}
\]
For the uniform measure \(\mu_i\) on \(A_i\), the sum of \(|\widehat\mu_i(\xi)|^2\) over nonzero additive frequencies is \(\delta_i\), by Parseval with unnormalized Fourier transform. For each \(\xi\ne0\) the frequencies \(z\xi\), \(z\in Q\), are distinct. Thus the mean over \(z\) of the sum over \(\xi\ne0\) of \(|\widehat\mu_1(\xi)|^2|\widehat\mu_2(z\xi)|^2\) is at most \(\delta_1\delta_2/N\). Cauchy–Schwarz bounds the reciprocal support size of the convolution by its collision probability, giving (2). In particular, using consecutive monomial shifts gives the two-width inequality
\[
            \Delta_{b+c+R-1}\le\Delta_b\Delta_c/R,
                  \qquad 1\le R\le\operatorname{ord}_p x.             \tag{3}
\]
Each sum uses an initial \(b\)-site word and a \(c\)-site word starting at one of the positions \(b,\ldots,b+R-1\).

## Overlapping copies bound the gain at the supplied width

Choose a dissociated sublist \(B\) of size \(d\). For \(1\le k\le d\), its nonempty subsets of size at most \(k\) give exactly \(N_k=\sum_{j=1}^k\binom dj\) distinct nonzero scalars. For each such \(z\), multiplying an element of \(A\) by \(z\) gives a sum of at most \(k\) shifted copies of its word through site \(2b-2\). Consequently \(A+zA\subseteq(k+1)S_{2b}(x)\), where the factor on the right denotes an ordinary iterated sumset. The mixed doubling bound in the [block chaining argument](what-one-slow-doubling-determines-about-all-binary-collisions.md#chaining-consecutive-blocks) gives \(|2S_{2b}|\le e^{8v}a\), since \(S_{2b}=A+x^bA\). Polynomial growth of a binary box gives \(|sS_{2b}|\le |S_{2b}|(|2S_{2b}|/|S_{2b}|)^{1+6\lfloor\log_2s\rfloor}\). Applying (2) yields the finite estimate
\[
        C v\ln(2k)\ \ge\ D-\ln(1+\Delta_b^2/N_k).                    \tag{4}
\]
[Polynomial growth estimate (1)](../../solved-conjectures/research/lehmer-mahler-measure/polynomial-growth-and-rectification-of-binary-subset-sums.md)

When \(a>p/2\) we have \(S_{2b}=\mathbb F_p\) directly by the two-set pigeonhole principle, so \(v=D\). Otherwise \(D\ge\ln2\). If \(D\le cd\), take \(k=\lceil8D/\ln(2+d/D)\rceil\), decreasing the absolute \(c\) as needed. This choice gives \(k\le d\) and \((d/(32k))^k\ge e^{4D}\). Indeed, when \(k=1\) we have \(\ln(2+d/D)\ge8D\), and the claim follows for \(d/D\) sufficiently large. For \(k\ge2\), \(k\le16D/\ln(2+d/D)\), so \(\ln(d/(32k))\ge\frac12\ln(2+d/D)\) once \(d/D\) is sufficiently large. In particular \(N_k\ge(d/k)^k\ge e^{4D}\). Equation (4) gives the first part of (1).

## Disjoint copies give full field coverage by ordinary binary words

For the same \(B\), choose \(k\) independent uniform elements \(U_0,\ldots,U_{k-1}\) of \(B\), and form \(Z=\sum_{i<k}x^{2bi} U_i\). For every \(z\) attained by \(Z\), the genuinely binary support satisfies
\[
                     x^{2kb}A+zA\subseteq S_{(2k+1)b}(x).              \tag{5}
\]
Indeed place a copy of the word representing the second input at \(2bi+j_i\), where \(x^{j_i}=U_i\) and \(0\le j_i<b\). All copies have disjoint physical sites. The final independent input occupies the last \(b\) positions. The second input is repeated with exactly the same digits in all copies.

For completeness the number of scalars available in (5) is at least \((d/(16k))^k\). Write \(\psi(\xi)=d^{-1}\sum_{u\in B}e^{2\pi i\xi u/p}\). For uniform \(\xi\) and any real \(s\), convexity on \([-1,1]\) bounds the moment generating function of \(d\Re\psi\) by \((\cosh s)^d\). Indeed the product of the chords has mean its constant term by dissociation. The same bound applies to the imaginary part and the two negatives. Hence \(\Pr(d|\psi|>w)\le4e^{-w^2/(4d)}\), and integration gives \(\mathbb E|\psi|^{2k}\le4(4/d)^k k!\le(16k/d)^k\). By Parseval and Hölder the collision probability of \(Z\) is at most this last moment, since all \(k\) factors are invertible dilations of \(\psi\). Cauchy–Schwarz gives the asserted support size. Deleting zero costs at most one scalar. Combining (2) and (5) gives
\[
       \Delta_{(2k+1)b}\le\frac{\Delta_b^2}{(d/(16k))^k-1}            \tag{6}
\]
whenever the denominator is positive. With the choice made after (4), its right side is strictly less than one. Two consecutive blocks now cover the field by the two-set pigeonhole principle, giving the width bound in (1). Everything above uses the actual prime-field support. No hypothesis on the order or on an algebraic lift has entered (1).

The slope test needs enough distinct scalars for (2) to reduce the original deficit. For instance (4) uses only \(2^d-1\) possible scalars even when every subset is allowed. For \(D\gg d\) its right side can be negative. In particular this argument does not establish a positive uniform exponential rate for small-support multipliers.

## A mixed ratio set gives a gain also at sparse supports

Let \(B_k\) be the set of residues represented by at most \(k\) of the first \(b\) powers, including zero, for \(1\le k\le b\). The following bound holds at every prime, width and multiplier, without the condition \(D\le cd\):
\[
    v\gg \max_{1\le k\le b}\frac{\min\{D,\ln|B_k|\}}{\ln(2k)}
      \ \ge\ \frac{\min\{D,\ln a\}}{\ln(2b)}.                          \tag{7}
\]
Here and in the last comparison the first inequality carries an absolute constant. Thus at \(b=\lceil\log_2p\rceil\), whenever \(p^\eta\le a\le p^{1-\eta}\) for a fixed positive \(\eta\), the next \(b\) original bits multiply the support by at least \(\exp(c_\eta b/\ln b)\). This improves the earlier \(b(\ln\ln b/\ln b)^3\) exponent in that regime. Taking \(k=d\) also gives \(v\gg\min(D,d)/\ln(2d)\). Neither implication requires a multiplicative-order hypothesis.

Here is the elementary ratio-set argument. Put \(B=B_k\), and let \(R=(A-A)/(B-B)\) with nonzero denominators. Since \(0\in R\), if \(R\ne\mathbb F_p\) there exists \(r\in R\) with \(r+1\notin R\): otherwise repeated addition of one gives the entire field. The map \((a_0,b_0)\mapsto a_0+(r+1)b_0\) on \(A\times B\) is injective. Write \(r=(g-h)/(s-t)\), with \(g,h\in A\), \(s,t\in B\) and \(s\ne t\). Clearing the denominator gives the values
\[
      s a_0-t a_0+g b_0-h b_0+s b_0-t b_0 .
\]
Every one of these six products belongs to \(k S_{2b}\), since at least one of its two words has at most \(k\) occupied positions. Negative copies of a binary support are translates of positive copies, so the entire image lies in a *single* translate of \(6k S_{2b}\). Its size is \(a|B|\).

If \(R=\mathbb F_p\), (2) with the full nonzero slope set gives an \(r\in R\) for which
\[
 |A+rB|\ \ge\ \frac{p}{1+(p/a-1)(p/|B|-1)/(p-1)}
                 \ \ge\ \tfrac13\min(p,a|B|).
\]
The denominator of this \(r\) is again a difference of sparse words. Clearing it this time uses just the first four products above. Thus in both cases \(6k S_{2b}\) has size at least \(\tfrac13\min(p,a|B|)\). Apply binary-box polynomial growth as in (4) and subtract \(\ln a\). The absolute subtraction \(\ln3\) is harmless when \(\min(D,\ln|B|)\ge2\ln3\). For the remaining case, if \(a>p/2\) then \(v=D\); otherwise Cauchy–Davenport gives \(|A+x^bA|\ge2a-1\ge3a/2\). This proves (7).

In particular this argument continues to give information far from full coverage. For example if \(a=p^{\eta(p)}\le\sqrt p\), it gives \(v\gg\eta(p)\, b/\ln b\) at natural width. If \(\eta(p)\) itself tends to zero, (7) does not give a source-independent rate. The logarithmic cost here comes from realizing an actual product as an iterated sum of shifted ordinary binary words.

The endpoint \(k=b\) of (7) also follows implicitly from the [earlier slow-doubling inverse](what-one-slow-doubling-determines-about-all-binary-collisions.md). When that inverse applies, the native marked factor has degree \(O(v)\) and log Mahler measure \(O(v/b)\) at small \(v/b\). The native embedding box and norm then bound \(\ln a\) by \(O(v\ln(2b))\). Outside that range either \(v\gg b\) or \(D\ll v\ln(2+v)\). The ratio-set proof instead controls the entire measured profile \(|B_k|\), also through the intervening range where \(D\ll v\ln(2+v)\), by the same finite-field calculation.

## What the ratio bound can yield under dyadic iteration

The scalar count in (7) is at most the number of input masks at the chosen weight. Put
\[
 U_b=\max_{1\le k\le b}\frac{\ln\big(\sum_{j=0}^k\binom bj\big)}{\ln(2k)}.
\]
Then \(U_b=(\ln2+o(1))b/\ln b\). Taking \(k=\lceil b/2\rceil\) gives the lower estimate because at least half of all masks have that weight or less. For \(k\ge b/(\ln b)^2\), the numerator is at most \(b\ln2\) and the denominator at least \(\ln b-2\ln\ln b\). Below that cutoff the numerator is at most \(k\ln(eb/k)+O(\ln(2k))=O(b\ln\ln b/(\ln b)^2)\), uniformly, while the denominator is at least \(\ln2\). For \(n=2^m\), consequently
\[
 \sum_{j=1}^m U_{n/2^j}=(\ln2+o(1))\frac n{\ln n}.                   \tag{8}
\]
For \(j\le m/2\) the terms divided by \(n/\ln n\) are bounded by a constant times \(2^{-j}\) and tend to \((\ln2)2^{-j}\) for fixed \(j\). The remaining scales contribute \(O(\sqrt n)\). This arithmetic ceiling concerns only the expression on the right of (7). Even maximal scalar counts at every scale give at most order \(n/\ln n\) for the sum of those lower-bound expressions. Individual support counts, and the information they carry beyond (7), can be much larger.

For an exact check on any further dyadic argument, put \(g_b=\ln Y_b\) and denote the actual local gain by \(v_b=g_{2b}-g_b\). Every initial binary word splits into two blocks, so \(0\le v_b\le g_b\). At \(n=2^m\),
\[
 \frac{g_n}{n}=g_1\prod_{j=0}^{m-1}
 \left(1-\frac{g_{2^j}-v_{2^j}}{2g_{2^j}}\right).
\]
In particular, with \(S=\sum_{j=0}^{m-1}(1-v_{2^j}/g_{2^j})\), one has \(g_1e^{-(\ln2)S}\le g_n/n\le g_1e^{-S/2}\). This follows from the chord and tangent bounds for \(\ln(1-u/2)\) on \([0,1]\). A source-uniform bound on this sum of actual relative losses is equivalent to a positive uniform support exponent at dyadic widths. A fixed estimate \(v_b\ge\eta g_b\), \(0<\eta<1\), instead gives the power lower bound \(g_n\ge g_1n^{\log_2(1+\eta)}\) by itself.
