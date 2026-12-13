# Correcting the cubic error in an ordinary Salem prefix prediction

Let a Salem number have logarithmic Mahler measure \(H\), degree \(d\), and contracting conjugate \(\lambda=e^{-H}\). Observe the ordinary endpoint of \(n\) fair signs on its first \(n\) powers. An affine change gives the same observation and prefix experiment for fair binary digits. Write \(\epsilon=d\ln(2n)/n\). Assume \(n\ge 8d+8\), \(1\le m\le n/2\), and \(H+\epsilon\) sufficiently small. All constants below are absolute.

At each of the first \(m\) steps, let \(Y\) be the remaining endpoint, \(v\) its first power column, and \(C\) the covariance of the remaining endpoint in the integral power basis. Put \(q=v^{\mathsf T}C^{-1}v\) and \(z=v^{\mathsf T}C^{-1}Y\). Predict sign \(s\) with probability \(e^{sB}/(2\cosh B)\). The cubic choice
\[
 B=\frac{z}{1-q}+\frac{z^3-3qz}{6}                                      \tag{1}
\]
has mean relative entropy from the true ordered prefix posterior at most \(Cm(H^5+\epsilon)\). At a fixed source, taking the residual width to infinity first, its per-step cost is
\[
 \frac{1913}{1080}(1-e^{-2H})^5+O(H^6).                                 \tag{2}
\]
The assertion about the coefficient as \(H\downarrow0\) applies along any such Salem sequence if one exists. There is also a scalar prediction using the contracting coordinate alone with per-step cost \(C(\epsilon+e^{-c/H})\) at every retained width. The two costs imply convergence in mean total variation for a growing prefix whenever the respective total bound tends to zero. At natural prime width \(n=\lceil\log_2 p\rceil\), all these predictions apply to true field endpoints at every reducing root whenever \((2n)^d e^{(n-1)H}<p\). This condition makes the native endpoint determined by its reduction through the signed difference norm. No order restriction enters. [Finite Gram estimates, native entropy and norm transfer](the-sharp-cubic-cost-of-predicting-ordinary-prefix-bits.md)

## The cubic and quintic corrections

Use \(N\) for the residual length and \(I_N\) for the information the remaining endpoint carries about its first sign \(\xi\). Its one-step predictive cost is exactly \(I_N-\mathbb E[\xi B]+\mathbb E\ln\cosh B\). Write \(z=\sum_j a_j\xi_j\) with the first coefficient \(a_0=q=\sum a_j^2\), and \(S_4=\sum a_j^4\). At the linear predictor \(B=z/(1-q)\), the gradient of the expected log likelihood along \(z^3-3qz\) is \(2S_4+O((H+\epsilon)^4)\). Indeed \(\mathbb E\xi(z^3-3qz)=-2q^3\), while the linear and cubic terms of \(\tanh B\) against this test give \(-2S_4-2q^3+O((H+\epsilon)^4)\). The corresponding negative Hessian is \(6q^3+O((H+\epsilon)^4)\). In the limiting Salem row, \(S_4=q^3/(2-q)\), giving the coefficient \(1/6\) in (1).

Here is the expansion through the next two powers, including a way to reproduce the coefficient in (2). In the infinite row put \(q=1-\lambda^2\) and \(Z=q\sum_{j\ge0}\lambda^j\xi_j\). Its cumulant of order \(2k\) is \(\kappa_{2k}(\xi)q^{2k}/[1-(1-q)^k]\), from independence. Write \(M_j=\mathbb E Z^j\), with \(M_0=1\). The moment recursion \(M_j=\sum_{k=1}^j\binom{j-1}{k-1}\kappa_k M_{j-k}\) gives, up to \(O(q^6)\),
\[
\begin{aligned}
 M_2&=q,& M_4&=3q^2-q^3-q^4/2-q^5/4,\\
 M_6&=15q^3-15q^4-13q^5/6,& M_8&=105q^4-210q^5,& M_{10}&=945q^5.
\end{aligned}
\]
Set \(A=(1-q)^{-1}-q/2\), so \(B=AZ+Z^3/6\). Subtract \(Aq+(3q^2-2q^3)/6\) from \(-\tfrac12\ln(1-q)\) and add the even Taylor terms of \(\mathbb E\ln\cosh(AZ+Z^3/6)\) through degree ten in \(Z\), using the displayed moments. The result is \(1913q^5/1080+O(q^6)\). Taylor remainders are valid in expectation since the sign sum has even moments of order \(2k\) bounded by \((2k-1)!!q^k\), and the relevant derivatives of \(\ln\cosh\) are bounded. The true limiting information differs from \(H=-\tfrac12\ln(1-q)\) by \(O(H e^{-c/H})\), by the native heat estimate for the fair collision and the endpoint packing upper bound in the linked note. This proves (2).

At finite width denote the geometric row by \(a^*\), its first coefficient by \(q_*=1-e^{-2H}\), and extend the measured row by zero. The finite Gram estimate gives \(q-q_*=\|a-a^*\|_2^2=O(\epsilon)\). Both sup norms are \(O(H+\epsilon)\). Thus each even power sum from order four through ten changes by at most \(C(H+\epsilon)^{5/2}\sqrt\epsilon\), by factoring powers and applying Cauchy–Schwarz. Ordinary moments are polynomials in these sums and \(q\). The mixed moment in (1) uses exactly \(3q^2-2q^3\). The entropy estimate gives \(H-CH e^{-c/H}\le I_N\le H+C\epsilon\). Therefore at each retained site the error relative to the leading term in (2) is at most
\[
 C\big((H+\epsilon)^6+\epsilon+(H+\epsilon)^{5/2}\sqrt\epsilon\big).
\]
This gives (1)'s prefix bound by the likelihood chain rule. It also retains the coefficient in (2) uniformly if \(\epsilon=o(H^5)\).

At infinite width an explicit quintic correction cancels even this fifth-order cost. Write \(P_1=Z\), \(P_3=Z^3-3qZ\), \(P_5=Z^5-10qZ^3+15q^2Z\). Add
\[
             (5/6)q^2P_1+(2/3)qP_3+(7/180)P_5                         \tag{3}
\]
to (1). To verify, put \(G_j=\mathbb E[(\xi-\tanh B)P_j]\). The moments above give \(G_1=5q^3/6+O(q^4)\), \(G_3=4q^4+O(q^5)\), \(G_5=14q^5/3+O(q^6)\). The mixed moments can be obtained from \(\mathbb E[\xi e^{tZ}]=\tanh(qt)\mathbb E[e^{tZ}]\). After scaling each \(P_j\) by \(q^{-j/2}\), the Hessian converges to the diagonal \((1!,3!,5!)\) with error \(O(q)\), by the same even moments and \(1-\operatorname{sech}^2 B\le B^2\). The gain in log likelihood through order five is consequently \(q^5[(5/6)^2+4^2/6+(14/3)^2/120]/2=1913q^5/1080\). The cubic Taylor remainder in the correction has size \(O(q^{15/2})\) by the sign moment bound. Thus the quintic prediction costs \(O(H^6)\) in this fixed-source width limit.

## A contracting-coordinate prediction with exponentially small error

Put \(q_*=1-\lambda^2\), \(U=\sqrt{q_*}\sum_{j\ge0}\lambda^j\xi_j\), and \(R=\sqrt{q_*}/(1-\lambda)\). Then \(|U|\le R=O(q_*^{-1/2})\). For \(v>0\) let \(g_v\) be the density of \(U+vG\), where \(G\) is an independent standard Gaussian. Take \(\delta=\exp(-c_0/q_*)\) with an absolute sufficiently small \(c_0>0\). For a residual word of length \(N\) compute the normalized contracting value \(U_N=\sqrt{q_*}\sum_{j<N}\lambda^j\xi_j\) from the observed native endpoint, undoing the power shift first. Draw \(V\) from the kernel \(U_N+\lambda^N U'+\delta G\), with \(U'\) an independent copy of \(U\). Use as the probability of sign \(s\) the **average over this kernel** of
\[
 \frac{g_{\delta/\lambda}((V-s\sqrt{q_*})/\lambda)}
      {\sum_{a=\pm1}g_{\delta/\lambda}((V-a\sqrt{q_*})/\lambda)} .
\]
Averaging specifies deterministic probabilities for each input. The marginal joint law of the first sign and \(V\) is exactly that of \(\xi_0,U+\delta G\), at every finite width. The displayed ratio is its sign posterior. Jensen's inequality for negative log likelihood bounds the one-step cost of the averaged prediction by \(I_N-I(\xi_0;V)\).

Writing \(h(g)\) for differential entropy, self-similarity gives
\[
 I(\xi_0;V)=H+h(g_\delta)-h(g_{\delta/\lambda}).
\]
We show the differential entropy difference has absolute value \(O(e^{-c/q_*})\). The characteristic function \(\phi(t)=\prod_{j\ge0}\cos(\sqrt{q_*}\lambda^jt)\) obeys \(|\phi(t)|\le e^{-c t^2}\) for \(|t|\le1/\sqrt{q_*}\), by the quadratic bound on \(|\cos u|\) for \(|u|\le1\). At every higher frequency at least \(c/q_*\) consecutive factors have argument of absolute value in \([1/2,1]\), giving \(|\phi(t)|\le e^{-c_1/q_*}\). Fourier inversion on these two ranges yields
\[
 \max(\|g_\delta\|_\infty,\|g_{\delta/\lambda}\|_\infty)\le C,\qquad
 \|g_{\delta/\lambda}-g_\delta\|_\infty
      \le C\delta^2+C\delta^{-1}e^{-c_1/q_*}.
\]
Use \(c_0<c_1/3\). On \([-R-1,R+1]\), the function \(y\ln y\) is Hölder continuous of exponent \(1/2\) on the bounded range of these densities, so the integrated error is still exponentially small. Outside this interval both densities have Gaussian tails bounded by \(C\delta^{-1}\exp[-c(|x|-R)^2/\delta^2]\). Integrating their square roots bounds their differential entropy tails. This proves the claim. With \(I_N\le H+C\epsilon\), the total prefix cost is at most \(Cm(\epsilon+e^{-c/H})\), including for moving Salem sources.

Both the cubic and the smoothed predictions concern the ordinary endpoint with all its multiplicities. The exponential estimate uses an infinite stationary scalar law determined by the given source. The cubic and quintic formulas only require the finite Gram calculation.

## Finite polynomial predictions to any fixed order

For every fixed integer \(r\ge1\), there is a polynomial logit in the single measured coordinate \(U_N\) with per-step cost \(C_r(H^r+\epsilon)\). Its degree depends only on \(r\). Its coefficients require finitely many cumulants and Gaussian moments. There is no additional lower bound on the residual length.

Here use \(q=1-\lambda^2\), and write \(\varphi\) for the standard normal density. For each fixed \(J\), the preceding Fourier estimates give polynomials \(P_j\), independent of \(q\), such that
\[
 \left\|g_{\delta/\lambda}(u)-\varphi(u)
       \left(1+\sum_{j=1}^Jq^jP_j(u)\right)\right\|_\infty
                    \le C_Jq^{J+1}.                                    \tag{4}
\]
To compute them, expand \(\sum_{i\ge0}\ln\cos(\sqrt q\lambda^i t)\) through order \(q^J\). The coefficient of \(t^{2k}\) is that of \(\ln\cos t\) multiplied by \(q^k/[1-(1-q)^k]\). The first term is \(-t^2/2\). Exponentiating the correction and retaining powers through \(q^J\) gives a Gaussian times polynomials in \(t\); inversion gives the displayed Gaussian times polynomials in \(u\). For an error bound, on \(|t|\le q^{-1/(8J+8)}\) the convergent log-cos series beyond degree \(2J+2\) costs \(O_J(q^{J+1}|t|^{2J+4})\). The expansions of its finitely many rational coefficients and of the exponential leave an integrable bound \(C_J q^{J+1}(1+|t|)^{C_J} e^{-ct^2}\), including the small Gaussian smoothing error. On the rest of \(|t|\le1/\sqrt q\) both transforms have Gaussian tails. Above this range the smoothed transform has integral \(O(\delta^{-1}e^{-c_1/q})\), proving (4).

Take \(T=\sqrt{C_r'\ln(1/q)}\), with \(C_r'\) large enough that a variable with the subGaussian bound of \(V\) has tail probability \(O(q^{2r+2})\) there, and then take \(J>10(C_r'+r+1)\). Define \(L_J(u)\) as \(-u^2/2\) plus the formal logarithm of \(1+\sum_{j\le J}q^jP_j(u)\) truncated through \(q^J\). For \(|v|\le T\), both \(u_\pm=(v\mp\sqrt q)/\lambda\) have modulus at most \(2T\) for small \(q\). The Gaussian there is bounded below by a constant times \(q^{2C_r'}\); the polynomial perturbation tends to zero uniformly. Dividing (4) by this Gaussian then expanding the logarithm shows that \(B_r(v)=[L_J(u_+)-L_J(u_-)]/2\) is within \(O_r(q^r)\) of the exact sign logit. The log likelihood has derivative bounded by two in the logit. Outside this band its excess cost is at most \(\ln2+2|B_r(V)|\). The polynomial has bounded coefficients at small \(q\) and \(V\) has bounded moments of all fixed orders, so Cauchy–Schwarz bounds the mean tail cost by \(O_r(q^r)\).

Finally use \(\mathbb E[B_r(U_N+\lambda^N U'+\delta G)\mid U_N]\) as the finite logit. It is a polynomial in \(U_N\), with coefficients from the moments of the independent missing tail and Gaussian. Convexity of the negative log likelihood in its logit shows that this averaging costs at most the tested cross entropy at \(V\). Subtracting the actual conditional entropy gives the asserted bound, by the information comparison above.
