# When a return of the original binary walk is already its first reunion

Let \(c_j(\beta)\) and \(f_j(\beta)\) be the probabilities of a return and of a first positive-time return at time \(j\) for the binary difference walk \(z\mapsto\beta z+B-B'\) started at zero. Suppose \(\beta\) is a nontorsion algebraic unit at which there is a nonzero signed relation. Write \(L\) for the first width admitting one, choose a shortest signed tape, and let \(\pi>0\) be the probability of that tape or its negative. Set \(e=\lim -j^{-1}\ln c_j(\beta)\), \(R=e^e\), and \(s=R/2\). We have \(e<\ln2\), because at width \(L\) the collision probability strictly exceeds \(2^{-L}\) and the collision masses are supermultiplicative. A full radical means \(\gamma^m=\beta\) with \([\mathbb Q(\gamma):\mathbb Q(\beta)]=m\).

## A return across a specified cut

For positive \(a,b\) and \(1\le u\le a,\ 1\le v\le b\) one has
\[
 c_{a+b}\ \ge\ c_a c_b+
    c_{a-u}c_{b-v}(c_{u+v}-c_uc_v).                                  \tag{1}
\]
The first event is independent return of the two blocks on either side of the cut. For the second, require the outside blocks to return separately and the interior word of length \(u+v\) to return without meeting at its cut. These are disjoint events inside the full return. A shortest nonzero return has nonzero partial sums at every strict internal site, in either reading direction. If \(a+b\ge L\), choose \(u,v\ge1\) with \(u+v=L\) that fit across the cut. Then \(c_{u+v}-c_uc_v\ge\pi\); convolution by further independent bits makes \(c_j\) nonincreasing. Hence
\[
                c_{a+b}\ge(1+\pi)c_a c_b
                     \quad(a,b\ge1,\ a+b\ge L).                       \tag{2}
\]

For \(N=km+r\), \(0\le r<m\), the full radical has
\[
                     c_N(\gamma)=c_k(\beta)^{m-r}c_{k+1}(\beta)^r .
\]
Indeed its powers in the distinct residue classes modulo \(m\) are independent coordinates over the seed field. Given a full return, the corresponding seed bridges are therefore independent. At a cut \(m\le j\le N-m\) every lane has at least one site on each side; its total width is at least \(k\). For \(k\ge L\), (2) bounds the conditional probability of reunion at this cut by \((1+\pi)^{-m}\). A reunion at any positive time less than \(m\) requires the first digit difference to be zero, since all these powers are independent. Given the final reunion the analogous late event requires the last digit difference to be zero. The first and last zero events themselves give reunions at times \(1,N-1\). Consequently, with \(r_k=c_{k+1}(\beta)/c_k(\beta)\), for \(2\le r<m\),
\[
  0\le \left(1-\frac1{2r_k}\right)^2-
             \frac{f_N(\gamma)}{c_N(\gamma)}
       \le N(1+\pi)^{-m}.                                               \tag{3}
\]
For every remainder the same assertion holds with the square replaced by
\(1-c_{N-1}(\gamma)/c_N(\gamma)+c_{N-2}(\gamma)/(4c_N(\gamma))\).
This follows by inclusion–exclusion on the two boundary digits: prescribing one zero has probability \(1/2\) before the return, and the remaining word gives \(c_{N-1}\). Prescribing both gives \(c_{N-2}/4\). Formula (3) controls every one of the intermediate times on the same physical tape.

## The gap between the two exponential rates

Write \(t(\beta)=\liminf_{j\to\infty}-j^{-1}\ln f_j(\beta)\), with the value \(+\infty\) permitted. The signed one-site splice of two nontrivial first-return tapes gives \(f_{i+j-1}\ge4f_i f_j\) for \(i,j\ge2\). Iterating shows \(4f_{j}\le e^{-(j-1)t}\) for \(j\ge2\). Put \(a_j=R^j c_j(\beta)\), so \(0<a_j\le1\). Applying (2) repeatedly at equal cuts shows \(a_j\le(1+\pi)^{-1}\) for \(j\ge L\); below \(L\), \(a_j=s^j\). [First-return splice and its normalization](two-consecutive-first-reunions-of-binary-walks-with-three-fixed-comparisons.md#joining-two-first-returns)

There is also a bound independent of any relation. The tilted first-return masses \(b_j=R^j f_j(\beta)\) form a subprobability, since \(C(z)=1/(1-F(z))\) for the unscaled return and first-return generating functions and \(F(z)<1\) for \(0<z<R\). The numbers \(a_j\) are the probabilities of hitting time \(j\) in the renewal process with gap masses \(b_j\), allowing killing. Here \(b_1=s\). At \(j\ge2\), the renewal recursion gives \(a_j\le s a_{j-1}+1-s\). Hitting both \(j-1\) and \(j\) has probability \(s a_{j-1}\), so also \(a_j\le1-(1-s)a_{j-1}\). Maximizing the smaller bound gives
\[
       \theta:=\sup_{j\ge1}a_j\le 1-s(1-s)<1.                          \tag{4}
\]
In particular one may use \(\theta_0=0.764\) for every seed with \(e\le1/5\).

Every full radical has unrestricted rate \(e\) by the lane formula. Write \(t_m=t(\gamma)\). Then \(0\le t_m-e\ll_\beta m\theta^m\), and the implied constant can be absolute with \(\theta\) replaced by \(\theta_0\) for all \(e\le1/5\). Indeed if \(v=t_m-e>0\), the radical first-return series is analytic past \(R\); its value there must be one, since a value below one would increase the radius of its return series. The mass at time one is \(s\). There are no other first returns before time \(m\), and at every \(N\ge m\) the scaled first-return mass is at most \(\min(\theta^m,(R/4)e^{-(N-1)v})\), by the lane formula and the splice. Its sum is \(O(\theta^m[1+(1+m|\ln\theta|)/v])\) by splitting where the two bounds cross and summing the geometric tail. This sum must reach \(1-s\), which gives the assertion for large \(m\). The constants for the uniform statement are meant for sufficiently large \(m\), independent of the seed.

In fact the alternatives for a fixed seed are exact:
\[
 \begin{array}{ll}
 t(\beta)=e &: t_m=e\text{ for every full radical},\\
 t(\beta)>e &: a_j=A+O_\beta(\rho^j),\quad 0<A<1,\quad 0<\rho<1,\qquad
              t_m-e\sim(1-s)A^m .
 \end{array}                                                           \tag{5}
\]
To see the classification, \(t(\beta)>e\) makes the tilted first-return series analytic through the unit circle, with total mass one. Its value can equal one on that circle only at one since \(b_1>0\). The mean gap is finite and positive. Thus the tilted return series has a single simple pole on the circle, with coefficient \(A=(\sum j b_j)^{-1}>0\) multiplying \((1-z)^{-1}\); the analytic remainder has radius greater than one. Conversely exponential convergence of \(a_j\) to a positive \(A\) gives this meromorphic extension at one, so the tilted first-return series \(1-1/C(Rz)\) is analytic there. By Pringsheim its radius exceeds one. Exponential convergence to a positive limit passes from the seed to a fixed radical by the lane formula, and back by taking the positive \(m\)-th root along \(N=mj\). This proves the first line and the equivalence in the second; (4) bounds \(A<1\). It also shows, for instance, that \(\sum_j a_j^b<\infty\) for any positive integer \(b\) suffices for the equality alternative.

For the sharp asymptote let \(C_m\) be the return series of \(\gamma\) and take \(\kappa>0\) so small that \(\rho e^{2\kappa}<1\). Uniformly on \(|z|\le1+2\kappa/m\),
\[
 C_m(Rz)=\frac{A^m}{1-z}+B_m(z),\qquad
 B_m(z)=\frac1{1-sz}+O_\beta(m^2\theta^m).                            \tag{6}
\]
The first \(m\) coefficients are \(s^N\). For \(N=jm+r\ge m\), subtracting \(A^m\) from the product of the \(m\) lane coefficients costs at most \(O_\beta(m\theta^{m-1}\rho^j)\). Summing over the \(m\) residues and then the complete periods proves (6). Rouché on \(|z|=1+2\kappa/m\) shows that \(A^m+(1-z)B_m(z)\) has a unique zero inside, simple and real. Indeed \(B_m\) is zero-free there and the perturbation \(A^m\) is smaller than \(|(1-z)B_m(z)|\) on the contour. The zero is \(z_m=1+(1-s)A^m(1+o(1))\). The numerator \(1-z\) of \(1/C_m(Rz)\) does not cancel it, giving \(t_m-e=\ln z_m\).

This also computes the actual conditional probability in the transition window. If \(m\to\infty\), \(N/m^2\to\infty\) and \(NA^m\to u\in[0,\infty)\), then
\[
                \frac{f_N(\gamma)}{c_N(\gamma)}
                   \longrightarrow (1-s)^2 e^{-(1-s)u}.               \tag{7}
\]
In \(1-(1-z)/(A^m+(1-z)B_m(z))\), the residue at \(z_m\) is \(-(1-s)^2A^m(1+o(1))\). Cauchy's estimate on the smaller concentric contour bounds \(B_m'\) near one, so the term \((1-z_m)B_m'(z_m)\) tends to zero. Subtract the pole and use Cauchy's coefficient estimate on \(|z|=1+\kappa/m\), where both the function and the subtracted pole are bounded uniformly. The coefficient error is \(O((1+\kappa/m)^{-N})=o(A^m)\). The lane formula similarly gives \(R^N c_N(\gamma)\sim A^m\). This proves (7).

At every hyperbolic noninjective unit the positive-limit case applies. A difference state extendible to a full return is bounded at each expanding embedding by the geometric sum of the possible future digits in inverse powers, and at each contracting embedding by the geometric sum of the past digits. The integer order has only finitely many such states. Those reachable from zero and able to return to zero form one irreducible finite class, and the zero loop makes its return matrix primitive. Perron–Frobenius gives the required convergence. At the golden ratio \(\phi\), the reachable return states are \(0,\pm1,\pm(\phi-1)\); the strict expanding bound \(|z|<\phi\) excludes all other successor states. The resulting return function is
\[
 C_\phi(z)=\frac{1-z^2/8}{1-z/2-z^2/8+z^3/32}.
\]
Its positive pole is \(R\approx1.612126867\), with \(A\approx0.635116019\) and \((1-R/2)^2\approx0.03761139\). This gives a numerical example of (7) from the fair-bit law. [Hyperbolic carry representation](periodic-leading-constants-for-the-binary-counts-of-a-hyperbolic-unit.md)

## Linear spans with no local substitutions at the actual prime width

Fix any seed as above with \(H=\ln M(\beta)<\ln2\), write \(d=\deg\beta\), and take any fixed \(\epsilon>0\) with \(e+\epsilon<\ln2\). For every sufficiently large binary width \(n\), a positive fraction of the primes \(2^{n-1}<p\le2^n\) have a multiplier \(x\) of order exceeding \(\sqrt p\) with all the following properties.

* Its fair collision exponent \(-n^{-1}\ln c_n(x)\) differs from \(e\) by at most \(\epsilon\).
* Its fraction of first reunions among returns is at least \((1-e^{e+\epsilon}/2)^2-o(1)\).
* No signed difference tape can be changed on any one interval of length at most \(c_{\beta,\epsilon}n\) while preserving its endpoint. The assertion concerns the signed digits, so the two distinct pairs giving a zero digit count as the same tape.

Indeed there are arbitrarily large fixed \(k\) with \(r_k\ge e^{-e-\epsilon}\) by telescoping. Choose such \(k\ge L\) large enough that the rates at widths \(k,k+1\) are both within \(\epsilon\) of \(e\) and that the signed-value estimate below has exponent strictly less than \(\ln2\). At every large \(n\) choose a prime \(m\) with \(k+1/4<n/m<k+3/4\), by the prime number theorem on this fixed relative interval. All sufficiently large such primes give a full radical: the unit group of the seed field is finitely generated, hence \(\beta\) is an \(m\)-th power there for only finitely many primes; the prime-degree binomial criterion applies. Let \(\gamma^m=\beta\). Now \(m\asymp_k n\) and \(2\le n-km<m\). Formula (3) gives the stated fraction at \(\gamma\); the lane formula gives its rate. Its native degree is \(dm\), so a nonzero difference of two signed tapes supported in an interval of length at most \(dm\) cannot vanish there. Simultaneous changes on any union of sites having at most one site in each residue modulo \(m\) cannot preserve an endpoint either, by the same independence of lanes.

To transfer this to the original group, take one representative for each nonzero native value of a height-two signed polynomial of width \(n\). In each lane there are at most \((1+4(k+1))^d e^{kH}\) values by embedding-box norm packing; these are the original seed values, of width at most \(k+1\). Across all lanes the number is at most \(\exp[n(H+O_\beta(\ln k/k))]\). Each representative has integral norm of log absolute value at most \(dm\ln(2n)+(n-1)H\), since \(\ln M(\gamma)=H\). Thus the number of dyadic primes at which even one representative can vanish at any reduction is \(\exp[n(H+O_\beta(\ln k/k))+o(n)]\), negligible compared with the dyadic prime count. At every remaining prime all signed endpoint equalities, including the shorter prefixes and every local edit, are native.

For completeness, put \(X=2^{n-1}\). The prime ideal theorem gives \((1+o(1))X/\ln X\) pairs \((p,z)\) with \(z\) a field root of the fixed minimal polynomial of \(\beta\); the finitely many bad primes in the power order do not matter. Pairs of order at most \(\sqrt{2X}\) charge \(\ln X\) each to the norms of \(\beta^i-1\) through \(i\le\sqrt{2X}\). Their summed logarithms are at most \((H+o(1))X\). The resulting \(1-H>0\) surplus leaves a positive prime fraction, since a prime has at most \(d\) marked roots. Discarding \(p\equiv1\pmod m\) costs a fraction \(O(1/m)\) by Brun–Titchmarsh, uniformly at these prescribed \(m\). Every surviving \(z\) has a unique \(m\)-th root \(x\) of the same multiplicative order and this is a reduction of \(\gamma\). This proves the three claims. [Signed-value sieve on growing full radicals](how-much-native-degree-the-collisions-on-every-dense-layout-can-require.md)
