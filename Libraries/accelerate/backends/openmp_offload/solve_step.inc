! Copyright (C) 2026 The ALF project. GPL v3 or later, see LICENSE.
! Row J_ of the diagonal block of solve_eight. J_ is a constant, so that the small arrays stay in registers, see qr_step.inc.
      ur = dr(J_)*yr(J_) - di(J_)*yi(J_)
      ui = dr(J_)*yi(J_) + di(J_)*yr(J_)
      yr(J_) = ur
      yi(J_) = ui
      do i = J_+1, 7
        tr(i) = dble(a(r(i) + min(b+J_, n-1)*sq))
        ti(i) = sg*aimag(a(r(i) + min(b+J_, n-1)*sq))
      enddo
      do i = J_+1, 7
        yr(i) = yr(i) - (tr(i)*ur - ti(i)*ui)
        yi(i) = yi(i) - (tr(i)*ui + ti(i)*ur)
      enddo
#undef J_
