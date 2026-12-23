#pragma once
#include <algorithm>
#include <math.h>
#include <cmath>
namespace model 
{
    // Strain: immutable, the type is fixed at construction.    
    class Strain 
    {
    public:
        // the type identifier enum
        enum Type { X, Y };
        // TransitionWindow: a window eithin which transitions from exposed to active,
        // active to immune, or immune to susceptible can occur. there is a method returning 
        // a bool based on transition probability for every number of steps since exposure
        class TransitionWindow
        {
        public:
            const int begin; const int end;
            explicit constexpr TransitionWindow(int begin, const int end) : begin(begin), end(end) {}
        };
        // parameters for the expected_random_contact_transmission_successors function, see below
        class ExpectedRandomContactTransmissionParameter { public: const double t; const double f; const double k; };
              
        explicit constexpr Strain(Type type, ExpectedRandomContactTransmissionParameter erctp) noexcept 
            : type(type), erctp(erctp) {}

        constexpr Type get_type() const noexcept { return type; }
        
    private:
        const Type type;
        const ExpectedRandomContactTransmissionParameter erctp;
    };

} // namespace model
