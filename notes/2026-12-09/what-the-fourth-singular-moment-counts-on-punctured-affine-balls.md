# What the fourth singular moment counts on punctured affine balls

Fix an odd prime \(p\) and \(x\ne0\) in \(\mathbb F_p\). The directed affine walk sends \(y\) to \(xy\) or \(xy+1\), each with weight \(1/2\). Delete vertex zero and its incident edges, retaining the original weights. Let \(B_j\) be the vertices reachable from \(1\) in at most \(j\) steps of this punctured walk, with \(B_{-1}=\varnothing\). If \(S_m\) is the support of binary sums on \(1,x,\ldots,x^{m-1}\) and \(Y_m=|S_m|\), then
\[
                        S_m=\{0\}\,\sqcup\,B_{m-1}.
\]
Indeed, an ordinary word ending away from zero must leave zero for \(1\) immediately after its last visit there. Conversely, prepend enough waits at zero and one step from \(0\) to \(1\) to realize any such path as an ordinary word of exactly \(m\) steps.

Write \(P_m:\ell^2(B_{m-1})\to\ell^2(B_m)\) for the one-step punctured transition on this ball, using counting measure and columns for input. Put
\[
 T_m=\operatorname{tr}\big((P_m^*P_m)^2\big),\qquad
 a_m=\mathbf1_{\{x^{-1}\in S_m\}},\qquad b_m=\mathbf1_{\{-x^{-1}\in S_m\}} .
\]
For every \(m\ge0\) the following identity uses the actual singular values on the punctured ball:
\[
       Y_{m+1}-Y_m=3Y_m-8T_m-2-a_m-\tfrac52b_m.                      \tag{1}
\]
In particular, for \(n=\lceil\log_2 p\rceil\), put \(D_n=3-(8/n)\sum_{m<n}T_m/Y_m\). Then
\[
    (\ln2)\big[D_n-O(\ln(n+1)/n)\big]
                 \le \frac{\ln Y_n}{n}\le D_n.                        \tag{2}
\]
A uniform positive lower bound on the averaged fourth-moment deficit \(D_n\) is equivalent to uniform positive exponential growth of these subset sums on any specified family of prime–multiplier pairs as \(p\to\infty\). In particular Lehmer's conjecture is equivalent to the following statement. For each \(\varepsilon>0\) there is \(c_\varepsilon>0\) such that at most \(O_\varepsilon(X^\varepsilon)\) primes \(p\le X\) admit any \(x\) with \(D_n<c_\varepsilon\) and multiplicative order at least \((\log_2p)(\log_2\log_2\log_2p)\). Indeed the binary supports increase with width, and the maximum degree in the finite-field criterion is \(\lfloor\log_2p\rfloor=n-1\). Equation (2) converts the positive constants in either direction, allowing them to shrink. These are singular values of transitions on successive balls. The global eigenvalues of the punctured affine matrix are a different spectral statistic. [Finite-field equivalence, Theorem 4(c)](https://arxiv.org/html/1810.13363v2)

## Finite paths give the moment and the angular count

First keep zero. The ordinary transition \(F_m:\ell^2(S_m)\to\ell^2(S_{m+1})\) is, after permuting input by \(y\mapsto xy\), the operator \(f\mapsto(f+\tau_1 f)/2\) on \(A=xS_m\), using zero extension. If \(A\) is proper, decompose it into its runs in step \(1\) around the prime cycle. There are \(r=Y_{m+1}-Y_m\) runs because \(A\cup(A+1)=S_{m+1}\). On each run of length \(\ell\) the Gram matrix \(F_m^*F_m\) has diagonal \(1/2\) and off-diagonal \(1/4\) along the path. Its eigenvalues, as the sine basis shows, are
\[
                   \cos^2\!\frac{\pi j}{2(\ell+1)},\qquad
                                      1\le j\le\ell .                 \tag{3}
\]
Squaring the matrix and taking its trace counts the diagonal entries and the two orientations of each internal edge. It gives \(T_m^{\rm full}=(3Y_m-r)/8\). This trace formula also holds on the full circle, whose \(Y_m\) internal edges give \(r=0\).

To compute the effect of the hole, first remove input column zero. It has squared norm \(1/2\). Its Gram entries of size \(1/4\) with other columns occur exactly at the included inputs \(x^{-1}\) and \(-x^{-1}\). The loss from the trace is \(1/4+(a_m+b_m)/8\). Next remove output row zero. Its only possible remaining input is \(-x^{-1}\). When present, that Gram diagonal falls from \(1/2\) to \(1/4\), costing a further \(3b_m/16\). All other entries stay the same in this second deletion. This proves (1), including the empty initial ball. Writing \(\delta_m=r/Y_m\), one has \((\ln2)\delta_m\le\ln(1+\delta_m)\le\delta_m\). At a proper subset each step adds at least one point, so \(Y_m\ge\min(p,m+1)\). Summing the bounded correction in (1) divided by \(Y_m\) costs \(O(\ln(n+1))\), which proves (2).

For \(0\le t\le1\), count ordinary singular values \(\sigma\) with \((2/\pi)\arccos\sigma\le t\). On each path (3) counts within one of \(\ell t\), so the total count differs from \(tY_m\) by at most \(r\). On deleting one row and one column the count changes by at most two, by singular-value interlacing. This comparison uses thresholds \(0<t<1\); the endpoint \(t=1\) follows from the domain dimensions. All \(m<n\) are proper since \(2^{n-1}<p\). Thus if
\[
 C_n(t)=\frac1n\sum_{m<n}\frac1{Y_m}
       \#\big\{\sigma(P_m)\ge\cos(\pi t/2)\big\},
\]
then
\[
               \sup_{0\le t\le1}|C_n(t)-t|
               \le \frac{\ln Y_n}{n\ln2}+O(\ln(n+1)/n).               \tag{4}
\]
Consequently, along a sequence with \(\ln Y_n=o(n)\), the singular angles on the punctured balls, averaged with one vote per width, approach the uniform distribution. Conversely convergence to this distribution forces \(D_n\to0\) by integrating the continuous function \(\cos^4(\pi t/2)\), whose uniform mean is \(3/8\). This characterizes the slow sequence. It also makes (4) an estimate at shrinking angular widths exceeding its error.

## A count restricted to one angular sector

A single sector already detects the growth, after integrating its count. Put \(J_n=\int_0^{1/2}(t-C_n(t))\,dt\) and \(\bar\delta=n^{-1}\sum_{m<n}\delta_m\). Then
\[
             \frac{\bar\delta}{12}\le J_n\le
                   \frac{\bar\delta}{8}+O(\ln(n+1)/n).                 \tag{6}
\]
Only singular values at least \(1/\sqrt2\) enter the count. To see the constants, an ordinary run of length \(\ell\) contributes the integral of \(\ell t-\lfloor(\ell+1)t\rfloor\). With \(k=\ell+1\), the integral up to any \(s\le1\) equals
\[
               \frac{s(1-s)}2-\frac{\{ks\}(1-\{ks\})}{2k}.
\]
At \(s=1/2\) it equals \(1/8\) for even \(k\) and \((1-1/k)/8\) for odd \(k\ge3\). Deleting an input and an output can only decrease the count, by at most two. The resulting extra integral is between zero and one per width before normalization. This proves (6). Since \(\ln Y_n/n\le\bar\delta\le\ln Y_n/(n\ln2)\), the positive lower bound in the prime criterion can equivalently be imposed on \(J_n\). The uniform spacing predicted by a slow sequence has exactly zero limiting sector deficit.

## The determinant and the largest singular value

For the ordinary transition on a proper support, let the new digit be one with probability \(\theta\in(0,1)\), and denote the operator by \(F_{m,\theta}\). Each block of \(I-F_{m,\theta}^*F_{m,\theta}\) is \(\theta(1-\theta)\) times the path matrix with diagonal \(2\) and off-diagonal \(-1\). Its tridiagonal determinant is \(\ell+1\) before rescaling. Hence
\[
 \sum_{k\ge1}\frac1k\operatorname{tr}\big((F_{m,\theta}^*F_{m,\theta})^k\big)
    =-Y_m\ln[\theta(1-\theta)]-\sum_{\rm runs}\ln(\ell+1).             \tag{5}
\]
At each finite proper support the series already converges at the Abel boundary because the largest eigenvalue is strictly less than one. The sine basis gives its square singular norm as \(1-2\theta(1-\theta)(1-\cos[\pi/(M+1)])\), where \(M\) is the longest run. Any probability mass \(f\) on the old support therefore satisfies this same upper bound on \(\|F_{m,\theta}f\|_2^2/\|f\|_2^2\).

If the binary partition through \(m+1\) agrees with that at a marked algebraic unit \(\alpha\), one may take \(M\le1+\lfloor1/s_m\rfloor\), computing \(s_m\) from the expanding conjugates of \(\alpha^{-1}\) in the single-power bound. Indeed \(xS_m=x^m S_m(x^{-1})\), and under this scaling the newly appended direction \(x^{-m}\) for \(x^{-1}\) becomes \(1\). Reversing and rescaling each word transfers the agreement to \(x^{-1}\). Thus the largest singular value has an explicit gap on the original reachable layer wherever this lift is available. Its dependence on the conjugates still permits the gap to vanish. [Single-power bound and its prime windows](how-a-single-new-power-tests-the-expanding-conjugates.md)

## The Abel limit on the punctured balls

The puncture also admits an exact determinant. Use runs of \(A'=xS_m\setminus\{0\}\) and write \(G_m=P_m^*P_m\) at fair bias. Every run has (3) except the one ending at \(-1\), if present. On that run the final diagonal of \(G_m\) is \(1/4\) because the edge to zero has been deleted. With zero left endpoint, the sine eigenvector then satisfies \(f_{\ell+1}=-f_\ell\) on the right, giving eigenvalues \(\cos^2(\pi j/(2\ell+1))\), \(1\le j\le\ell\). Expanding the tridiagonal determinant, including the empty ball, gives
\[
        \det(I-G_m)=4^{-(Y_m-1)}
             \prod_{\ell\text{ ordinary}}(\ell+1)
             \prod_{\ell\text{ ending at }-1}(2\ell+1).                \tag{7}
\]
There is at most one factor in the second product. For bias \(\theta\), the prefactor becomes \([\theta(1-\theta)]^{Y_m-1}\) and the last factor becomes \(1+\ell/(1-\theta)\). This follows by increasing the last diagonal of the rescaled path matrix \(2I-\mathrm{Adj}\) by \(\theta/(1-\theta)\).

In particular the normalized Abel expansion has a uniform tail at the natural width. Let \(c_k=4^{-k}\binom{2k}{k}\), and define the deficit
\[
 L_n(z)=\sum_{k\ge1}\frac{z^k}{k}
        \left[c_k-\frac1n\sum_{m<n}\frac{\operatorname{tr}(G_m^k)}{Y_m}\right],
                   \qquad 0\le z\le1 .
\]
Every coefficient in brackets is nonnegative. On each proper layer, the diagonal of the \(k\)th power of the ordinary path matrix is bounded by the return probability \(c_k\) on the infinite line with probabilities \(1/4,1/2,1/4\). Deleting zero only decreases its nonnegative entries after restriction. Since \(c_k\le1/\sqrt{\pi k}\), truncating at \(K\) costs at most \(2/\sqrt{\pi K}\), uniformly in \(p,x,n,z\). The line sum at \(z=1\) is \(\ln4\) by integrating the central-binomial generating function. Therefore (7) gives
\[
 (\ln2)\bar\delta \le L_n(1)
   \le f\!\left(\bar\delta+O(\ln(n+1)/n)\right)+O(\ln(n+1)/n),
                  \qquad f(u)=u\ln(1+1/u),\quad f(0)=0.                \tag{8}
\]
Indeed removing zero changes the number \(r\) of runs by at most one. For \(r'\) remaining runs the sum of their \(\ln(\ell+1)\) lies between \(r'\ln2\) and \(r'\ln(1+(Y_m-1)/r')\), with zero for the empty ball. Replacing the terminal factor costs at most \(\ln2\). The missing input contributes \((\ln4)/Y_m\) to the deficit. Sum and use concavity and monotonicity of \(f\). This proves (8). In particular, if each fixed trace deficit tends to zero along a sequence, then their infinite sum also tends to zero. A positive limiting deficit must be visible at finite order. The explicit fourth singular moment in (1) already detects it.

One may keep the regularization fixed. For \(0<z<1\) write \(s=\sqrt{1-z}\), \(w=(1-s)/(1+s)\) and \(\lambda=(1+s)^2/4\). The exact determinant on the punctured ball is
\[
 \det(I-zG_m)=\lambda^{Y_m-1}
       \prod_{\ell\text{ ordinary}}\frac{1-w^{2\ell+2}}{1-w^2}
       \prod_{\ell\text{ ending at }-1}\frac{1-w^{2\ell+1}}{1-w}.      \tag{9}
\]
The ordinary tridiagonal recurrence has characteristic roots \(\lambda\) and \(\lambda w^2\). On the special run its last diagonal increases by \(z/4=\lambda w\); expansion on that diagonal gives the second factor. As \(z\uparrow1\), the two quotients tend respectively to \(\ell+1\) and \(2\ell+1\).

For instance take \(z=8/9\), so \(w=1/2\), \(\lambda=4/9\). The line sum is \(-\ln\lambda\), by the same central-binomial generating function. Each ordinary factor in (9) lies in \([5/4,4/3]\) and the possible special factor lies in \([7/4,2]\). The missing input contributes \(\ln(9/4)/Y_m\) and \(|r'-r|\le1\). Hence
\[
       \ln(5/4)\,\bar\delta
            \le L_n(8/9)\le\ln(4/3)\,\bar\delta+O(\ln(n+1)/n).        \tag{10}
\]
Thus at one fixed regularization the normalized log determinant deficit is comparable, with absolute constants, to the original per-site log growth. The required positive lower bound on either quantity over eligible multipliers remains open.

There is an equivalent comparison entirely within the given finite graph. Let \(P\) act on all \(p-1\) surviving vertices. Multiplication by \(x\) permutes these inputs. After this permutation they form just one run of length \(p-1\) ending at \(-1\). In particular its squared singular values are exactly \(\cos^2(\pi j/(2p-1))\), \(1\le j<p\), independently of \(x\). For \(z=8/9\) put
\[
 R_n=\frac1n\sum_{m<n}\frac{\ln\det(I-zG_m)}{Y_m}
                      -\frac{\ln\det(I-zP^*P)}p,\qquad
 g_n=\frac{\ln Y_n}{n}.
\]
The normalization counts the deleted vertex in both denominators. Formula (9) on the full graph gives
\[
  R_n=L_n(8/9)-p^{-1}\ln\big[(9/2)(1-2^{-(2p-1)})\big].
\]
At every \(m<n\) one has \(Y_m<p\), hence \(r\ge1\). The upper remainder in (10) before averaging is at most \(\ln(9/2)/Y_m\): at most one extra ordinary factor \(4/3\), a possible replacement costing at most the ratio \(2/(4/3)\) in the uniform upper bound, and the missing input factor \(9/4\). Thus \(1/Y_m\le\delta_m\) absorbs the full remainder. At every odd prime and multiplier,
\[
       \ln(5/4)\,g_n-\frac{\ln(9/2)}p
                       \le R_n\le\frac{\ln6}{\ln2}\,g_n.               \tag{11}
\]
This compares one fixed regularized spectral measurement with the growth of the binary sums, even when their rate tends to zero. All dependence on the multiplier enters through its reachable balls. The whole-graph singular spectrum is explicit at every prime.
