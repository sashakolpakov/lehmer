# What dyadic reductions of one actual binary word can detect

Let \(A=\mathbb Z_2[a]\) be free of rank \(d\) with power basis \(1,a,\ldots,a^{d-1}\), and let \(a\) be a unit. Write \(S_n=\sum_{i=0}^{n-1}B_i a^i\) for a sum with independent fair bits and \(E_{n,j}\) for its collision entropy in \(A/2^jA\), in nats. This ring can have several local factors. Suppose that for some positive integer \(t\),
\[
                  a^t=1+2C,\qquad C,\ 1+C\in A^\times.
\]
Given \(1\le r\le j\), put \(b=\lfloor n/(2d)\rfloor\). Then
\[
 rt\,2^{\lceil j/r\rceil-1}\le n/2
 \quad\Longrightarrow\quad
 0\le dj\ln2-E_{n,j}
 \le dj\ln\left(1+\exp[-b/(4j4^r)]\right).                    \tag{1}
\]
This controls the joint collision probability of all \(dj\) binary digits. It also lower bounds native fair entropy and the measured entropy at any prime mark with the same binary partition. The earlier [power-basis Hölder bound](fair-binary-growth-from-several-prime-directions-at-common-precision.md#one-fair-word-fills-the-required-finite-quotients) applies without this hypothesis and uses a number of bases proportional to \(4^j\).

## Reading all the digits of an additive character

At every \(h\ge0\) one has \(a^{t2^h}-1=2^{h+1}U_h\) with \(U_h\) a unit. Indeed \(U_0=C,\ U_1=C+C^2\), and further squarings preserve the reduction of \(U_1\) modulo two. For every \(0\le l<j\), realize \(2^l V_l\), with \(V_l\) a unit, as a product of at most \(r\) differences \(a^s-1\). Use the empty product for \(l=0\). Otherwise split \(l\) into \(\min(l,r)\) positive summands differing by at most one and take \(s=t2^h\) for each summand \(h+1\). The sum of the shifts is at most \(rt2^{\lceil j/r\rceil-1}\).

Write the additive character as \(\exp(2\pi i f(\cdot)/2^j)\), with the coefficients of the integral linear functional \(f\) uniformly distributed modulo \(2^j\). Put \(D(f)=\sum_{i<n}\|f(a^i)/2^j\|^2\), where the norm is distance to the integers and site indices start at zero. For each \(1\le k\le j\), expand the shift differences at \(l=j-k\). The circle triangle inequality and Cauchy–Schwarz over at most \(2^r\) terms give
\[
       \sum_{i<bd}\|f(V_{j-k}a^i)/2^k\|^2\le4^r D(f).
\]
Every translated sum stays inside the original interval. Repeated shifts are allowed. The squared fair characteristic function is at most \(\exp(-4D(f))\), by the cosine inequality \(\cos^2(\pi z)\le e^{-4\|z\|^2}\). Average the \(j\) lower bounds for \(D(f)\). Apply Hölder with exponent \(b\) over the \(b\) consecutive \(d\)-blocks in the resulting exponential. For \(b=0\) the conclusion follows directly from \(E_{n,j}\ge0\).

In any one block, conditional on \(f\bmod 2^{k-1}\), its next \(d\) coefficient bits add independent uniform choices of zero or a half-turn to the \(d\) phases at level \(k\). The \(d\) successive terms \(V_{j-k}a^i\) form a basis modulo two. For a pair of phases a half-turn apart, at least one has distance at least \(1/4\) from the integers. With exponential weight \(4b/(j4^r)\) the conditional expectation is at most \([(1+\exp(-b/(4j4^r)))/2]^d\). Integrate from \(k=j\) down to one. All remaining factors use only the earlier bits. Each block therefore gives the \(j\)-th power of this bound, and Hölder retains the same bound. Averaging squared Fourier coefficients over the dual proves (1).

For fixed \(A,t\), fixed \(0<\epsilon<1/2\), and all
\[
                         j\le(1/2-\epsilon)(\log_2 n)^2,              \tag{2}
\]
the pointwise relative error from uniform is at most \(\exp(-n^{c_\epsilon})\) once \(n\) is sufficiently large. Apply (1) separately to two half-words with \(r=\min(j,\lfloor(1/2-\epsilon/2)\log_2 n\rfloor)\). The shift expense is \(o(n)\), and \(j4^r\le n^{1-\epsilon+o(1)}\). The sum of squared nontrivial Fourier coefficients on each half is \(\exp(dj\ln2-E_{\lfloor n/2\rfloor,j})-1\). Cauchy–Schwarz between the independent halves bounds the relative pointwise error by the geometric mean of these sums. A surplus bit for odd \(n\) preserves the bound.

## At which precisions can uniformity be exact?

Suppose \(A/2A=\mathbb F_{2^f}\), with \(a\bmod2\) primitive of order \(t=2^f-1\). If \(C\bmod2\) has degree at least three over \(\mathbb F_2\), the fair word is exactly uniform at depth \(j\) after \(t2^{j-1}\) consecutive sites. Uniformity persists on every mask obtained from \(n\) sites by deleting fewer than
\[
                           2^{f-3}\lfloor n/(t2^{j-1})\rfloor          \tag{3}
\]
sites whenever this is positive.

For a primitive character at conductor \(2^j\), the defining \(\bar f\bmod 2\) is nonzero. On the residue field the three forms \(z\mapsto\bar f(z),\bar f(\bar C z),\bar f((\bar C+\bar C^2)z)\) are independent. A dependence would make \(\bar f\) vanish on all multiples of a nonzero field element. There are \(2^{f-3}\) nonzero solutions with respective values \(0,1,1\). Each is \(a^i\bmod2\) for a different \(0\le i<t\). For \(j\ge2\), choosing whether to add \(t\) to \(i\) prescribes the second bit of \(f(a^i)\), while keeping parity zero. Successive decisions whether to add \(t2^h\), \(1\le h\le j-2\), prescribe each remaining bit by the last form, preserving all earlier ones. In particular some \(i'<t2^{j-1}\) in each of these residue classes has \(f(a^{i'})=2^{j-1}\bmod2^j\). At \(j=1\), \(2^{f-1}\) classes have this half-turn directly. Repeat by periodicity modulo \(2^j\). Lower conductors have at least as many half-turns. One surviving half-turn makes the corresponding Fourier product zero, proving (3).

For comparison, a list of \(n\) primitive columns in any free binary module of rank \(f\ge2\) that gives exact uniformity modulo \(2^j,\ j\ge2\), must satisfy
\[
                       n\ge2^j(2^f-1)/(2^f-2).                        \tag{4}
\]
Each primitive dual character requires a half-turn. With \(q=2^j\) a fixed primitive column supplies it for exactly \(q^{f-1}-(q/2)^{f-1}\) of the \(q^f-(q/2)^f\) primitive characters. In rank one unit columns cannot supply any such half-turn.

At an unramified quadratic place, exact uniformity is impossible at any width for \(j\ge3\). For \(j\ge2\) a primitive linear functional vanishes on one projective line modulo \(2^j\). Its half-turn occurs on primitive vectors on the other of the two lines lifting the same line modulo \(2^{j-1}\). Choosing the kernel line arbitrarily shows that every projective line must be visited. At \(j=3\) there are twelve lines. Every unit has \(a^3=1+2v\), and \(\bar v+\bar v^2\in\mathbb F_2\) in the quadratic residue field. Thus \(a^6\) is scalar modulo eight and the powers visit at most six lines. Uniformity at higher precision would imply uniformity modulo eight.

## Two individually uniform places of Lehmer's unit

Let \(\lambda=1.17628\ldots\) be Lehmer's Salem number with minimal polynomial \(P=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1\). Modulo two it factors into \(T^5+T^3+T^2+T+1\) and \(T^5+T^4+T^3+T^2+1\), both irreducible. The first has no linear or irreducible quadratic factor, and the second is its reciprocal. Their roots generate the group of prime order \(31\). Hensel factorization splits \(A=\mathbb Z_2[T]/P\) into the two unramified factors. The residues of \(C=(a^{31}-1)/2\) are respectively \(T^4\) and \(T^4+T\), by monic reduction before division by two. Both have degree five. Each factor meets (3) individually, and the full product satisfies (1)–(2).

The joint law fails exact uniformity modulo eight at every width. In the original power basis use the functional with coefficients \((1,7,5,1,2,2,0,0,2,2)\) modulo eight. On the first 124 successive powers the counts for values \(0,\ldots,7\) are
\[
                            (8,20,22,20,0,16,22,16).
\]
To verify, start from \(v=(1,0,\ldots,0)\). Count the dot product with the given functional and replace all \(v_i\) simultaneously by \(v_{i-1}-P_i v_9\bmod8\), taking \(v_{-1}=0,\ P_i=[T^i]P\). After \(31,62,124\) steps the vectors are \((3,6,0,6,4,0,4,0,6,6)\), \((1,4,4,0,0,0,4,4,0,4)\), and the initial vector. Thus this character never has a vanishing Fourier factor. Its squared Fourier product over one period is \(2^{-152}\). Indeed the \(44\) visits to \(\pm2\) contribute \(2^{-44}\), and the two pairs \(\{\pm1\},\{\pm3\}\) have \(36\) visits each, giving \([\cos^2(\pi/8)\cos^2(3\pi/8)]^{36}=2^{-108}\). At width \(124k\) this character alone gives relative excess at least \(2^{-152k}\) above uniform collision probability. Projection propagates the failure of exact uniformity to every joint precision \(j\ge3\).

For every sufficiently large prime with \(P(x)=0\), the natural width \(n=\lceil\log_2 p\rceil\) has exactly the same binary partition as the native walk. A nonzero native signed difference has absolute norm at most \(n^{10}\lambda^{n-1}<p\). Both local readings are therefore deterministic functions of the same measured prime endpoint on its support. The number of distinct measured endpoints is at most \((Cn)^{10}\lambda^n\), by counting unit-size archimedean boxes of diameter less than one in each embedding and using integer norm separation. Its fair collision rate is at most \(\ln\lambda+O(\ln n/n)\). Reductions of order greater than \(\sqrt p\) occur at a positive lower proportion of primes in each sufficiently large dyad by the [degree-one norm count](the-first-zeros-of-the-even-return-polynomial-at-high-order-multipliers.md#a-sharp-fifth-power-scale-for-moving-reciprocal-sources).

Thus the individual dyadic channels reach exact uniformity through the optimal precision \(j=\log_2 n+O(1)\), while their joint reading approaches uniform with exponentially small relative error throughout (2). These observations coexist with the stated measured upper rate at this fixed unit. A uniform positive rate over all marked units of unbounded degree and arbitrarily small measure remains open.
