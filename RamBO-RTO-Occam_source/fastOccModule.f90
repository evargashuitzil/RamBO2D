! Module for fast Occam and fast blocky Occam

module fastOccModule
implicit none

! 0.85 correspond to 15% decrease that triggers exit
real :: rmsThreshold = 0.85  ! Escape if RMS < 0.85*startingRMS (0 disables)
                             ! Exit when RMS <= rmsThreshold*startingRMS

real, parameter :: rmsTargetTol = 0.01 ! tolerence for when the target RMS is reached
                                       ! note: the old version in the code was called rmsTolOcc and rmsTolblOcc
real, parameter :: rmsFlattenTol = 0.001 ! look at fminocc

end module fastOccModule

