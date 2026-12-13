# When concentration in one progression forces an independent power block

Let \(x\in\mathbb F_p^\times\) have order at least \(n\). Suppose an arithmetic progression \(P=a+d[0,L-1]\) with \(d\ne0\) contains at least \(\eta n\) of the powers \(x^i,\ 0\le i<n\). The translate and the step of \(P\) may depend on the mark. There are absolute constants \(c,C>0\) such that
\[
   \eta^2n\ge C,\qquad \ln(2L)\le c\eta\ln p
   \quad\Longrightarrow\quad
   \text{for some }1\le b\le4/\eta,\text{ every binary sum on }
        0,b,2b,\ldots<n\text{ is distinct}.                           \tag{1}
\]
The conclusion is an independent block of at least \(\eta n/4\) actual positions. It holds at the given prime and requires no test of a characteristic-zero source.

The earlier all-prime incidence theorem bounds the number of hits by \(O(\ln(2L)(1+n/\ln p))\). The additional conclusion here identifies a single short stride on which every binary digit can vary independently throughout the original window. The hypotheses can occur at intermediate widths. For example, take \(x=2\), \(n\to\infty\) with \(n=o(\ln p)\), and the interval \([1,2^{n-1}]\). The first \(n\) powers lie in this interval and are distinct modulo \(p\). [Earlier all-prime progression bound](../../solved-conjectures/research/lehmer-mahler-measure/how-often-geometric-powers-visit-short-arithmetic-progressions.md)

## A short rational power and its faithful range

Write \(z_i\in[0,L-1]\cap\mathbb Z\) for the selected lift of \((x^i-a)/d\) at each hit. Among the gaps between consecutive hits, at most \(\eta n/4\) exceed \(4/\eta\), since their total length is less than \(n\). Under \(\eta^2 n\ge1000\) there are two distinct pairs of hits \(i,i+b\) and \(j,j+b\) with the same \(1\le b\le4/\eta\). In particular \(2b<n\). The powers are distinct, so
\[
               x^b=\frac{z_{i+b}-z_{j+b}}{z_i-z_j}
                   =u/v\bmod p
\]
for coprime nonzero integers \(u,v\) with \(H=\max(|u|,|v|)\le L\). Since \(x^b\ne\pm1\), \(H\ge2\). The affine origin is removed at every hit by one shared integer
\[
             c_0=v z_{i+b}-u z_i,\qquad W_j=(u-v)z_j+c_0.
\]
In fact \(W_j\equiv (u-v)x^j/d\not\equiv0\bmod p\), and \(0<|W_j|\le4L^2\).

Split hit indices into their residue classes modulo \(b\). In each class measure the gaps in steps of \(b\), and break the list into chains where a gap \(k\) remains joined precisely when \(k\ln H<\ln(p/(8L^2))\). Write \(D=\ln(p/(8L^2))>0\). A joined gap gives an identity over the integers,
\[
                      v^k W_{j+bk}=u^k W_j.
\]
The two sides agree modulo \(p\) and their difference has magnitude strictly less than \(p\). If the first and last hits of a chain are separated by \(t\) steps of \(b\), the same identity holds there by iteration. Coprimality gives \(v^t\mid W_j\) at the first hit and \(u^t\mid W_{j+bt}\) at the last. Thus the chain has at most \(1+\ln(4L^2)/\ln H\) hits. The sum of the gap lengths in steps of \(b\), over all residue classes, is at most \(n\). The number of chains is at most \(b+n\ln H/D\). We have proved the finite bound
\[
           \eta n\le \left(b+\frac{n\ln H}{D}\right)
                       \left(1+\frac{\ln(4L^2)}{\ln H}\right).         \tag{2}
\]

For instance take \(c=1/1000,\ C=1000\) in (1). Then \(D\ge(\ln p)/2\), \(b\le\eta n/8\), and \(n(\ln H+\ln(4L^2))/D\le\eta n/8\). Hence (2) gives \((n/b)\ln H\le4\ln(2L)/\eta\). For \(r=1+\lfloor(n-1)/b\rfloor\le2n/b\) one has \(\ln(rH^{r-1})\le2r\ln H<\ln p\). Any nonzero signed polynomial of degree less than \(r\) is nonzero at the rational number \(u/v\). After removing an initial monomial, its two extreme coefficients are units, so its only possible rational roots are \(1,-1\). Multiplying by \(v^{r-1}\) gives a nonzero integer of absolute value at most \(rH^{r-1}<p\). Its reduction is nonzero at the given mark, which proves (1).

There is a bound on the powers alone without either size assumption in (1). At every prime one has
\[
     \frac1n\#\{i<n:x^i\in P\}
        \ll \sqrt{\frac{\ln(2L)}n}+\frac{\ln(2L)}{\ln p}.             \tag{3}
\]
If the left side \(\eta\) is at most a sufficiently large constant times either term there is nothing to show. Otherwise (1)'s hypotheses apply and the bound \((n/b)\ln H\le4\ln(2L)/\eta\), with \(b\le4/\eta,\ H\ge2\), implies (3).

## The part of an attainable set that can occupy a progression

For any nonempty \(A\subseteq\mathbb F_p\) write
\[
 \Phi(A)=\frac1{n|A|}\sum_{i<n}|(A+x^i)\setminus A|,\qquad
 \tau=\frac{|A\cap P|}{|A|}.
\]
Uniformly over all primes, marks, sets and progressions under the order assumption above,
\[
   \tau\ll \Phi(A)+n^{-1/2}
                    +\frac{\ln(2|A|)}n+\frac{\ln(2L)}{\ln p}.         \tag{4}
\]
At the actual binary support \(A=S_n(x)\), its conductance is at most \((\ln |A|)/(2n\ln2)\). In particular at \(n\asymp\ln p\), \(h=(\ln |S_n|)/n\), every progression of length at most \(|S_n|^K\) captures at most \(O_K(h+n^{-1/2})\) of the uniformly distinct endpoints, with constants also depending on the width comparability. The earlier all-prime progression bound already implies a stronger estimate depending only on \(\Phi(A)\) and \(L\). The proof below also extracts the independent stride when the incidence threshold in (1) holds. [Prior all-prime cut estimate](../../solved-conjectures/research/lehmer-mahler-measure/how-often-geometric-powers-visit-short-arithmetic-progressions.md#cuts-concentrated-in-short-progressions)

Put \(B=A\cap P\). The translates \(B+x^i\) have total multiplicity at least \(n|A|(\tau-\Phi(A))_+\) inside \(A\). Cauchy–Schwarz on these multiplicities gives at least \(n^2|A|(\tau-\Phi(A))_+^2\) ordered incidences in which two translates meet at the same point. Each ordered pair of translates contributes at most \(|B|\), and a nonempty meeting forces \(x^i\in x^j+P-P\). When \(\tau>0\), some one progression of length at most \(2L-1\) therefore contains a fraction
\[
                  \eta\ge(\tau-\Phi(A))_+^2/\tau
\]
of the original powers. If \(\tau>2\Phi(A)\) then \(\eta\ge\tau/4\). Unless \(\eta\ll n^{-1/2}+\ln(2L)/\ln p\), apply (1) to obtain an independent physical block of size at least \(\eta n/4\).

For clarity, an independent sublist \(J\) has \(|J|\ln2\le \ln|A|+n\Phi(A)\ln2\). Start at a uniform point of \(A\); adding the fair binary digit at site \(i\) increases its entropy by precisely \((\ln2)|(A+x^i)\setminus A|/|A|\). The information gained about an independent fresh digit can only decrease when previous independent noise has already been added. After using the selected digits the entropy is at least \(|J|\ln2\) by conditioning on the starting point. This proves the bound and (4). The stated conductance of the ordinary support follows by counting the internal cube edges of lexicographically first endpoint representatives. [Original binary support and its edge boundary](../../solved-conjectures/research/lehmer-mahler-measure/the-binary-support-itself-is-a-small-cut-in-the-power-cayley-graph.md)
