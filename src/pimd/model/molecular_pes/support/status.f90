! A process executes one PES call at a time, including all nested AD work.
! The C++ boundary clears this status before calling the kernel and discards
! all outputs on failure.
module pimd_pes_status
   use iso_c_binding, only: c_int
   implicit none
   integer(c_int), bind(c, name="pimd_pes_error") :: pes_error = 0
end module pimd_pes_status
