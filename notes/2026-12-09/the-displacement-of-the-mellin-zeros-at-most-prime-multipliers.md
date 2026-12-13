# The displacement of the Mellin zeros at most prime multipliers

At an odd prime let \(Q=\ln p,\ n=\lceil\log_2p\rceil,\ u=\ln2,\ v=\ln3\). For \(x\in\mathbb F_p^\times\), \(\mathcal M_{n,x}(s)\) denotes the Mellin transform of the mean binary log doubling divided by the sampling density and the width. Put
\[
 d=u/v,\qquad L=\ln(1/d),\qquad t_j=2\pi j/L,\qquad
 z_{j,n}=1-\frac{v-u}{2 Q L}\,t_j^2+i t_j .
\]
For each fixed \(A>0\), outside \(O_A(p/n^A)\) multipliers at **each** sufficiently large prime, the following estimates hold simultaneously.

* For every fixed \(C>0\) and \(1\le |j|\le C\sqrt n\), a simple zero has real part \(1-(v-u)t_j^2/(2QL)+O_{A,C}((1+|j|)\ln n/n)\) and imaginary part \(t_j+O_{A,C}((1+|j|)\ln n/n)\).
* There is an absolute \(c>0\) such that for \(1\le |j|\le c\sqrt{n\ln n}\) there is exactly one zero counted with multiplicity within \(n^{-1/4}\) of \(z_{j,n}\), once \(n\) is large enough in terms of \(A\).

In the first assertion the zero is also the unique one in a fixed sufficiently small disk about its indicated center. When \(|j|/\sqrt n\to\tau>0\), its real part tends to \(1-[(v-u)/(2uL)](2\pi\tau/L)^2\). Even when \(|j|=o(\sqrt n)\), the real displacement has the displayed leading term if \(|j|/\ln n\to\infty\). The imaginary displacement tends to zero throughout both ranges. The exceptional count applies also to a proportion tending to one of primitive roots, by choosing \(A>2\). The fixed-frequency bulk transform and the count in a fixed strip have a larger exceptional-set saving available. [Prime root count and regularized transform](which-regularized-zeros-are-already-present-at-most-multipliers-in-every-prime.md)

## A finite transform with an exact beta mixture

For \(q=2,3\) write \(\ell_q(m)=\mathbb E_m\ln Y_q(J,x)\), where \(J\) is a uniform \(m\)-subset of the \(n\) positions and \(Y_q\) uses digits \(0,\ldots,q-1\). Put \(L_q=\ln q\) and \(\eta_q(m)=\min(mL_q,Q)-\ell_q(m)\). The root-count estimate gives one exceptional set as above such that on its complement
\[
     0\le\eta_q(m)\le T=C_A\ln n,\qquad
     \eta_q(m)=0\quad(0\le m\le\lfloor n/10\rfloor).                 \tag{1}
\]
Indeed the sum over all \(x\) of the mean collision probability in excess of \(q^{-m}\) is at most \(n\), by the degree bound for a nonzero difference. Markov and Jensen give the first bound simultaneously over all \(m,q\). The second excludes roots of all nonzero height-two differences on at most \(n/10\) sites. The binomial count for these roots is \(O(n e^{0.465n})\), absorbed in \(O_A(p/n^A)\). Coupling adjacent slices by adding one site shows \(0\le\ell_q(m+1)-\ell_q(m)\le L_q\). Before the corner of the truncated line the sequence \(\eta_q\) is increasing and afterwards it is decreasing. The single crossing step can go either way, so its total variation is at most \(2T\).

For a sequence \(f\) on \([0,n]\) let \(B_nf(\theta)=\mathbb E f(\operatorname{Bin}(n,\theta))\). Define \(\mathcal M_n^0\) by replacing the measured \(\ell_q(m)\) in
\[
 \mathcal M_{n,x}(s)=n^{-1}\int_0^1\theta^{s-2} B_n(\ell_3-\ell_2)(\theta)\,d\theta
\]
by \(\min(mL_q,Q)\). Write \(k_q=\lfloor Q/L_q\rfloor,\ \delta_q=Q/L_q-k_q\). For \(p>3\) sufficiently large, \(1\le k_q\le n-1\). Then the exact rational identity is
\[
 \begin{split}
 s(1-s)\mathcal M_n^0(s)&=v A_3(s)-u A_2(s),\\
 A_q(s)&=\frac{\Gamma(k_q+s)\Gamma(n)}{\Gamma(k_q)\Gamma(n+s)}
                      (1+\delta_q s/k_q)
         =(1+\delta_q s/k_q)\prod_{l=k_q}^{n-1}(1+s/l)^{-1}.          \tag{2}
 \end{split}
\]
To see this, put \(P_q=n^{-1}B_n(\min(mL_q,Q))\). The forward differences of the truncated sequence are \(L_q\) through increment \(k_q\), then \(\delta_q L_q\), then zero. Differentiating the Bernstein polynomial shows that \(-P_q''(\theta)d\theta/L_q\), together with mass \(P_q'(1)/L_q\) at one, is the mixture of \(\operatorname{Beta}(k_q,n-k_q)\) and \(\operatorname{Beta}(k_q+1,n-k_q-1)\) with weights \(1-\delta_q,\delta_q\). Here \(\operatorname{Beta}(n,0)\) means a point mass at one. Its \(s\)-moment is \(A_q(s)\). In particular at the binary endpoint \(k_2=n-1\),
\[
                       A_2(s)=(n-1+\delta_2s)/(n-1+s).
\]
Two integrations by parts for \(P_3-P_2\), initially at real \(s>1\), give (2). The boundary values at one cancel because \(P_3(1)=P_2(1)=Q/n\); the derivative boundary terms are the specified atoms.

## Uniform error on the vertical lines used to count zeros

For \(\sigma=\operatorname{Re}s\), \(|\sigma|\le O(\ln n)\), and \(|\operatorname{Im}s|\ge1\),
\[
 |s(1-s)(\mathcal M_{n,x}-\mathcal M_n^0)(s)|
       \le \frac{C(1+|s|)T}{n}\exp(C(1-\sigma)_+).                  \tag{3}
\]
In fact \((B_n\eta_q)'=n\sum_{m=0}^{n-1}(\eta_q(m+1)-\eta_q(m))\binom{n-1}{m}\theta^m(1-\theta)^{n-1-m}\). Only \(m\ge\lfloor n/10\rfloor\) contribute. The kernels including the leading \(n\) are probability densities. If \(\sigma\ge1\) their \(\theta^{\sigma-1}\) moments are at most one. Otherwise bound by the moment of \(\theta^{-J}\), with \(J=\lceil1-\sigma\rceil\). This equals \(\prod_{l=0}^{J-1}(n-l)/(m-l)\le 30^J\) throughout this range for sufficiently large \(n\). By the total variation estimate, integration by parts in the defining transform of \(B_n\eta_q/n\) gives (3), including the upper boundary contribution \(\eta_q(n)/n\). The exact initial zeros in (1) justify integration at negative real parts as well.

## Locating the finite zeros

The ratio in (2) has a uniform expansion when \(|s|\le C\sqrt{n\ln n}\):
\[
 \ln\frac{A_3(s)}{A_2(s)}
     = s\ln d+\frac{v-u}{2Q}\,s(s-1)
           +O_C\!\left(\frac{(1+|s|)^3}{n^2}\right).                 \tag{4}
\]
Use the branch at zero and expand the logarithms of the finite products. Uniformly for \(k=k_q\asymp n\) one has \(\sum_{l=k}^{n-1}l^{-1}=\ln(n/k)+\tfrac12(k^{-1}-n^{-1})+O(n^{-2})\) and \(\sum l^{-2}=k^{-1}-n^{-1}+O(n^{-2})\). The numerator \(1+\delta_qs/k\) changes the leading coefficient of \(s\) to \(\ln((k+\delta_q)/n)+O(n^{-2})\). Subtracting for the two alphabets gives \(\ln d\) exactly in the ratio of these effective corner positions. Also \(k_3^{-1}-k_2^{-1}=(v-u)/Q+O(n^{-2})\). This proves (4). The binary \(A_2(s)\) stays uniformly close to one in that range.

Put \(\gamma=(v-u)/(2Q)\). For \(s=z_{j,n}+\zeta\), \(|\zeta|\le c_0\) with \(c_0>0\) a small absolute constant, (4) gives
\[
      \frac{v A_3(s)}{u A_2(s)}-1
           = e^{-L\zeta}-1
              +O\!\left(\frac{1+|t_j|}{n}
                         +\frac{(1+|t_j|)^3}{n^2}\right)             \tag{5}
\]
uniformly for \(|t_j|\le C\sqrt{n\ln n}\), with constants allowed to depend on \(C\). Indeed \(\ln(v/u)+s\ln d\) cancels \(-\gamma t_j^2\) from \(\gamma s(s-1)\) at the indicated real displacement, modulo \(-2\pi i j\). The remaining imaginary term is \(O(|t_j|/n+|t_j|^3/n^2)\); the square of the horizontal displacement divided by \(n\) fits the same error. Variation of the quadratic over the disk contributes \(O((1+|t_j|)/n)\).

Divide the left side of (2) and its measured counterpart by \(uA_2(s)\). In the range \(1\le|j|\le C\sqrt n\), (3) and (5) approximate the measured expression by \(e^{-L\zeta}-1\) to within \(O_{A,C}((1+|j|)\ln n/n)\) throughout the disk. Its comparison function has a single simple zero and modulus \(\gg|\zeta|\). Rouché on the fixed disk and on the smaller circle at a sufficiently large constant times the stated error proves the first result. All these disks avoid \(s=0,1\), and the transforms are holomorphic there.

In the larger range \(|j|\le c\sqrt{n\ln n}\) the negative real part of the center is bounded in magnitude, when negative, by \(C_1c^2\ln n\). Choose the absolute \(c\) so small that the exponential in (3) costs at most \(O(n^{1/12})\) on all the disks. The error from (3) is then \(O_A(n^{-5/12}(\ln n)^{3/2})\) and that in (5) is \(O((\ln n)^{3/2}/\sqrt n)\). Both are \(o(n^{-1/4})\). Rouché on the asserted circle proves the second result. This describes actual zeros at individual prime multipliers; their arithmetic spacing in imaginary part persists as the real parts move to the left.

## Counting all zeros in a fixed vertical strip

Fix real \(a<b\). There is \(c_{A,a,b}>0\) such that, on the same set of multipliers,
\[
\begin{split}
 \#\{s:\mathcal M_{n,x}(s)=0,\ a\le\operatorname{Re}s\le b,\ 
                   |\operatorname{Im}s|\le c_{A,a,b}n/\ln n\}
   ={}&\frac L\pi\sqrt{\frac{2QL}{v-u}}
           \left(\sqrt{(1-a)_+}-\sqrt{(1-b)_+}\right)
                +O_{A,a,b}(\ln n).                                    \tag{6}
\end{split}
\]
The count includes multiplicities. In particular this strip contains no zeros between heights \(C_{a,b}\sqrt n\) and \(c_{A,a,b}n/\ln n\), in either direction.

Write \(s=\sigma+i t\), and initially enlarge the given real-part interval by one at either end. For \(1\le |t|\le n\), the product expression (2) gives
\[
             |A_3(s)/A_2(s)|\le C_{a,b}\exp(-c_{a,b}t^2/n),
              \qquad |A_2(s)|\ge c_{a,b}.
\]
Indeed the quotient retains the factors \((1+s/l)^{-1}\) for \(k_3\le l<k_2\), a positive fraction of the integers through \(n\). Their real factors \((1+\sigma/l)^{-1}\) cost only \(O_{a,b}(1)\) in total product, and \(\ln(1+(t/(l+\sigma))^2)\gg t^2/n^2\) on this range. The two endpoint factors have bounded ratio, and the explicit binary formula gives the second inequality. At \(C_{a,b}\sqrt n\le |t|\le c_{A,a,b}n/\ln n\) one now has \(|vA_3/(uA_2)|<1/4\), while (3) divided by \(uA_2\) costs less than \(1/4\) after choosing the two constants in order. This proves the zero exclusion.

Throughout the remaining range \(1\ll |t|\le C_{a,b}\sqrt n\), equations (3)–(4) approximate the measured numerator after division by \(uA_2\) by
\[
               \exp[-L(\sigma-1)-\gamma t^2-iLt]-1+O_{A,a,b}(\ln n/\sqrt n).
\]
Its real exponential factor is uniformly bounded above and below on this range. If the measured expression vanishes, \(t\) is within \(O_{A,a,b}(\ln n/\sqrt n)\) of some \(t_j\) and \(\sigma=1-\gamma t^2/L+O_{A,a,b}(\ln n/\sqrt n)\). The zero is thus in one of the already counted fixed disks in the enlarged strip. Bounded frequencies give no additional zeros, by the compact convergence to \(u^s\Phi(s)\), removing the common pole at zero by multiplication by \(s\). Conversely, every listed zero whose center lies in the strip except for its positional uncertainty is counted. The height cutoff exceeds the height of every such center.

Counting the centers gives the main term in (6) up to an \(O(1)\) rounding term. At either real boundary the sharper displacement \(O_{A,a,b}((1+|j|)\ln n/n)\) makes only \(O_{A,a,b}(\ln n)\) indices ambiguous. Indeed, after multiplication by \(Q\), they satisfy \(|j^2-w|\le C_{A,a,b}(1+|j|)\ln n\) for the corresponding real \(w\). This confines \(|j|\) to distance \(O_{A,a,b}(\ln n)\) from \(\sqrt{\max(w,0)}\), including the boundary tangent to the curve at real part one.
