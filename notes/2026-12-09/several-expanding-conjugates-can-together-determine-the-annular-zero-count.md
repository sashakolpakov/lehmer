# Several expanding conjugates can together determine the annular zero count

Let a nonzero algebraic number have \(k\) distinct positive real conjugates \(\beta_j>1\). Write \(H_0=\sum_{j=1}^k\ln\beta_j\), and use \(Z_n\) for the full signed-return polynomial on its first \(n\) powers. For fixed \(k\), along any sequence with \(H_0\downarrow0\) and \(nH_0/\ln(1/H_0)\to\infty\),
\[
      \limsup \frac{\ln Z_n(C H_0)}{nH_0}\le (2C-1)_+
                                      \qquad(C>0).                     \tag{1}
\]
There is no minimum separation between the conjugates. The same conclusion holds if all selected conjugates are negative with absolute value greater than one, or after simultaneously inverting the conjugates. More generally the proof below allows a conjugation-stable collection of distinct complex conjugates \(\beta_j=e^{H_0(a_j+i b_j)}\), with \(a_j>0\), \(\sum a_j=1\) and \(\max|b_j|\) bounded. In this last formulation \(H_0=\sum\ln|\beta_j|\), with each member of a nonreal pair included. The argument gives (1) uniformly for \(C\) ranging in a compact subinterval of \((0,\infty)\) when the normalized decay rates are bounded below.

At the original width \(n=\lceil\log_2 p\rceil\), let \(v\to0\) denote the fair binary collision exponent per site at a multiplier of order above \(\sqrt p\). Suppose that at most a fixed number of positive expanding conjugates of the marked source from the projection theorem together satisfy \(H_0/v\to1\). Then the actual prime polynomial \(P_x\) of **even** signed returns satisfies
\[
    \frac{\#\{z:P_x(z)=0,\ |z|\le Rv\}}{nv}\longrightarrow
              \frac4\pi\sqrt{(R^2-1/4)_+}\quad(R>0).                  \tag{2}
\]
The rescaled zeros have limiting density \(1/\pi\) along each line \(\Re w=\pm1/2\) and the largest outer radius missing half the annular reference count is \((2/\sqrt{15}+o(1))v\). This includes sequences where each of the individual log moduli is bounded away from the whole rate \(v\). The same conclusions hold under the indicated common sign or inversion and under the stated complex hypotheses. Full equality of modular and algebraic subset-sum fibers is unnecessary. [Uniform real-parameter comparison under merging of endpoints](reading-the-two-lines-of-zeros-without-exact-lifting-at-the-prime.md)

## Coordinates with bounds independent of gaps between roots

Write \(h=H_0\). First assume \(a_j\ge\eta>0\), \(|b_j|\le L\) and \(k\) fixed. Reverse the word and evaluate at reciprocal powers. A signed return then gives a zero vector sum of the evaluated columns \((\beta_j^{-i})_j\). We may make any invertible real linear change of coordinates in the real space where nonreal coordinates occur as conjugate pairs. Define \(w(s)\) by taking the curve \((e^{-(a_j+i b_j)s})_j\) in the basis formed by its first \(k\) derivatives of orders zero through \(k-1\) at zero. This is a real basis of that space by the Vandermonde determinant and conjugation symmetry. Thus \(w(s)=e^{Ms}e_1\), with \(w^{(j)}(0)=e_{j+1}\) for \(0\le j<k\). The last column of \(M\) comes from the monic polynomial with roots \(-(a_j+i b_j)\); its other columns shift to the next basis vector. The matrices lie in a compact family of stable real companion matrices even when distinct roots converge to repeated ones. In particular both \(M\) and \(M^{-1}\) have uniformly bounded operator norms, and \(\det e^{Ms}=e^{-s}\). Constants below may depend on \(k,\eta,L\) and a compact range for \(C\).

Uniformly for \(s\ge0\) these matrices satisfy \(\|e^{Ms}\|+\|e^{M^{\mathsf T}s}\|\le K e^{-cs}\). For instance use unitary triangularization over the complex numbers and integrate successively upwards in a triangular matrix; the bound is \(K(1+s^{k-1})e^{-\eta s}\). For the dual flow choose the quadratic norm \(\|u\|_Q^2=\int_0^\infty|e^{M^{\mathsf T}s}u|^2ds\). It is uniformly equivalent to the Euclidean norm by exponential decay and by the uniform operator bound on \(M\) near time zero. Its derivative squared along the dual flow is \(-|e^{M^{\mathsf T}s}u|^2\). Hence the norm decreases at an exponential rate bounded above and below by uniform positive constants.

Given a dual frequency \(u\), let \(T(u)\) be the first nonnegative time at which \(\|e^{M^{\mathsf T}s}u\|_Q\le1\). Its sublevel set at time \(s\) has volume \(V_Qe^s\), where \(V_Q\) is the volume of the unit ball in the quadratic norm. For \(s\le T(u)\) and \(T(u)>0\), the dual state has Euclidean norm at least \(c e^{c(T(u)-s)}\).

## Oscillations on the logarithmic time interval

Write \(F(s)=u\cdot w(s)\). On any subinterval of length at most one, all derivatives of orders up to \(k+1\) have magnitude at most \(K\) times the norm of the dual state at its right endpoint. At each point some derivative of order \(1,\ldots,k\) has magnitude at least \(c\) times that same norm. Indeed these \(k\) derivatives are the coordinates of \(M^{\mathsf T} e^{M^{\mathsf T}s}u\) in the standard basis. The derivative bounds and the mean-value theorem allow the interval to be partitioned into a bounded number of short cells so that one such derivative, chosen at the midpoint of each cell, stays large throughout it. For a derivative of order \(j\ge2\) the one-dimensional van der Corput bound on that cell is \(O_k(\lambda^{-1/j})\) for lower derivative bound \(\lambda\). For \(j=1\), integration by parts gives \(O(\lambda^{-1})\) because the second derivative is also bounded by \(O(\lambda)\). [Derivative test of van der Corput, Lemma 2.5](https://www.math.ucla.edu/~tao/247b.1.07w/notes8.pdf#page=5)

Take unit intervals backwards from \(S=\min(T(u),B')\) for any \(B'>0\), including a possible partial interval. Their dual-state lower bounds form a geometric progression as one moves backwards. The sum of the oscillatory integral bounds is consequently \(O(1)\), uniformly in the frequencies and the roots. This gives
\[
        \int_0^{B'}[1-\cos F(s)]ds\ge \min(T(u),B')-O(1).             \tag{3}
\]

## The block and its iteration

Choose \(B=\kappa\ln(1/h)\) with a sufficiently small constant \(\kappa>0\), \(m=\lceil B/h\rceil\), \(B'=mh\), \(D=e^{MB'}\). Let \(S=\sum_{i=1}^m\xi_i w(ih)\), where the signed digits \(0,1,-1\) have probabilities proportional to \(1,Ch,Ch\). Use dual frequencies \(u\in D^{-\mathsf T}[-1,1]^k\), so \(|u|\le K e^{KB'}\). Expanding the log modulus of the characteristic product of \(S\) tilted by any \(\sigma\in\{-1,1\}^k\) gives
\[
       \ln|\mathbb E e^{(\sigma+iu)\cdot S}|
           \le -2C\min(T(u),B')+O(1).
\]
In detail, replacing \(\cosh(\sigma\cdot w(ih))\) by one in the linear term costs \(O(h\sum_i|w(ih)|^2)=O(1)\), and the quadratic log remainders cost \(O(mh^2)\). The Riemann-sum error in \(h\sum_i\cos F(ih)\) is at most \(h\int_0^{B'}|F'(s)|ds\le K h|u|\), bounded by the choice of \(\kappa\). Now apply (3).

The dual box has volume \(2^ke^{B'}\). On \(T(u)\le B'\) integrate using the sublevel volumes \(V_Qe^s\), including the unit ball at \(T=0\). The rest of the box costs at most its volume times \(e^{-2CB'}\). A product of squared sinc kernels in the coordinates of \(D^{-1}\) bounds the mass of any translated box \(v+D[0,1]^k\) by the dual integral times \(O(|\det D|)\). Choosing \(\sigma\) according to the signs of \(v\), and using the bounded diameter of the physical box, gives
\[
   \Pr(S\in v+D[0,1]^k)
        \le K(1+B')\,e^{-|v|}\exp[-\min(2C,1)B'].                   \tag{4}
\]

Let \(f(x)=(1+|x|)^{-J}\) with \(J>k\) sufficiently large. In bounding \(\mathbb E f(D^{-1}(x-S))\), sum (4) on boxes based at \(x+D\ell\), \(\ell\in\mathbb Z^k\). We claim the sum of \((1+|\ell|)^{-J}e^{-|x+D\ell|}\) is \(O(f(x))\). For \(|x|\le1\) this is summability. For \(|x|>1\) and \(|D\ell|\le |x|/2\) the exponential gives \(O(e^{-|x|/2})\) after summation. Otherwise \((1+|\ell|)^{-J}\le K |x|^{-J}\|D\|^J\), and \(\sum_\ell e^{-|x+D\ell|}\le K|\det D|^{-1}=K e^{B'}\) by integration over its bounded-diameter tiles. Choose \(J\) large enough that \(\|D\|^J e^{B'}\) is bounded. This proves the claim.

The positive block operator thus sends \(f\) to at most \(K(1+B')e^{-\min(2C,1)B'}f\). Iterating the full blocks, using \(f(0)=1\) and conditioning on the last incomplete block, bounds the probability of a zero vector word. Unnormalizing gives
\[
 \frac{\ln Z_n(Ch)}{nh}\le (2C-1)_+
      +O\!\left(\frac{\ln(2+B)}{B}+\frac{B}{nh}+h\right).             \tag{5}
\]
The possible ill-conditioning of the initial Vandermonde matrix does not enter (5); all the estimates after the basis change are uniform at colliding rates.

For positive real conjugates with rates allowed to approach zero, pass on any subsequence to convergent normalized ratios and discard those with zero limit. The remaining fixed list has total log modulus \(h'\sim h\), and its normalized rates are bounded below. Every return still vanishes on this smaller list. Apply (5) with \(t/h'=Ch/h'\to C\) to prove (1). The same argument works with bounded complex angles in the stated conjugation-stable setting because discarded conjugate pairs have identical rates. Flipping the signs of odd digits and reversing the word justify a common negative sign or inversion, respectively.

Finally (1) transfers as an upper bound to the prime by the real-parameter comparison at the single selected algebraic source. The lower bound there is \(P_x(t)\ge\max(1,(1+2t)^n e^{-nv}/2)\). The complex Fourier comparison and the subharmonic argument cited in the first section then prove (2) and the annular statement.

## Expanding real conjugates of mixed signs

Formulas (1) and (2) also hold for a selected list of expanding real conjugates of arbitrary signs, with \(h\) the sum of their log moduli. Write \(\alpha\) for the source and \(\beta=\alpha^2\). For the normalized ternary digit characteristic function write \(f_t(\theta)=(1+2t\cos\theta)/(1+2t)\). If \(\alpha\) has no opposite pair of conjugates, the \(k\) selected squared conjugates of \(\beta\) are distinct positive numbers of total log modulus \(2h\). Separate the even and odd sites in the native Fourier integral for the zero probability and apply Cauchy–Schwarz. On each parity the integral of the squared product is the zero probability at \(\beta\) for a lane of length \(\lfloor n/2\rfloor\) or \(\lceil n/2\rceil\), with two independent copies of the original ternary digit at each site. Indeed restriction of a Haar character to the subgroup generated by that lane is Haar, and its common factor \(1\) or \(\alpha\) does not change equality. The original probability is at most the geometric mean of these two bounds.

For these doubled digits the proof of (4)–(5) is unchanged with step \(2h\) and activity parameter \(C=t/h\): the log characteristic for a site is twice the original log, with linear coefficient \(4t=2C(2h)\) and error \(O(t^2)\). The estimates in the iteration are for normalized probabilities. The resulting loss in their negative logarithms is at least \(nh\min(2C,1)-o(nh)\); multiplication by \((1+2t)^n\) gives (1).

If any two conjugates are opposites, the minimal polynomials of \(\alpha\) and \(-\alpha\) agree, so all conjugates occur in opposite pairs and \([\mathbb Q(\alpha):\mathbb Q(\beta)]=2\). Indeed the minimal polynomial is even since its nonzero constant coefficient precludes an odd polynomial, and halving the exponents gives an irreducible polynomial of \(\beta\). Now the even lane in \(\mathbb Q(\beta)\) and the odd lane in \(\alpha\mathbb Q(\beta)\) must vanish separately, so their independent zero probabilities multiply. Complete the selected list under taking opposites; its log-modulus sum \(h'\) belongs to \([h,2h]\). The distinct positive squared conjugates of \(\beta\) from these pairs have total log modulus exactly \(h'\). Apply the single-digit estimate at each lane with activity \(t/h'\). Together the two lanes give the negative log lower bound \(n\min(2t,h')-o(nh)\ge n\min(2t,h)-o(nh)\). The uniformity for compact activity ranges justifies varying \(h'/h\), after passing to a subsequence and discarding vanishing normalized rates as above. The comparison at the prime is made only after the two lanes have been estimated natively, so it makes no assumption of independent parity lanes in the prime field.
