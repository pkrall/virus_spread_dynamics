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
        // a function computing the numbers of exposures caused by contact with the active case 
        // invoking the fuction in the step expose step, in an epidemiologically naive populationn
        // the function takes strain parameters and a random variable as arguments
        // preferred values are e.g. f~2*infectious period, k=0.001, t=0.2, which gives an average
        // of ~0.025 for f=10. Note that the population will become supercritical if the product 
        // of this function times expected product of cluster size and attack rate times infectious 
        // period times population susceptibility gets >1.  
        int expected_random_contact_transmission_successors(double r)
        {
            return std::max(static_cast<int>(std::floor(log(r * erctp.f  + erctp.k) / log(erctp.t))),0);
        }
    private:
        const Type type;
        const ExpectedRandomContactTransmissionParameter erctp;
    };

} // namespace model
