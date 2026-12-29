#ifndef BEHAVE_CONTAIN_ENUMS_H
#define BEHAVE_CONTAIN_ENUMS_H

//------------------------------------------------------------------------------
/*! \enum ContainTactic
\brief Identifies the possible fire containment tactic.
are assigned.
*/

namespace ContainAdapterEnums
{
    struct ContainTactic
    {
        enum ContainTacticEnum
        {
            HeadAttack = 0,     //!< Containment forces attack fire head
            RearAttack = 1      //!< Containment forces attack fire rear
        };
    };

    //------------------------------------------------------------------------------
    /*! \enum ContainStatus
    \brief Identifies the current fire containment status.
    */
    struct ContainStatus
    {
        enum ContainStatusEnum
        {
            Unreported = 0,     //!< Fire started but not yet reported (init() not called)
            Reported = 1,     //!< Fire reported but not yet attacked (init() called)
            Attacked = 2,     //!< Fire attacked but not yet resolved
            Contained = 3,     //!< Fire contained by attacking forces
            Overrun = 4,     //!< Attacking forces are overrun
            Exhausted = 5,     //!< Fire escaped when all resources are exhausted
            Overflow = 6,     //!< Simulation max step overflow
            SizeLimitExceeded = 7,      //!< Simulation max fire size exceeded
            TimeLimitExceeded = 8	    //!< Simulation max fire time exceeded
        };
    };

    struct ContainFlank
    {
        enum ContainFlankEnum
        {
            LeftFlank = 0,   //!< Attack left (upper) flank only (full production)
            RightFlank = 1,   //!< Attack right (lower) flank only (full production)
            BothFlanks = 2,   //!< Attack both flanks (half of production per flank)
            NeitherFlank = 3    //!< Attack neither flank (inactive)
        };
    };
}

#endif
