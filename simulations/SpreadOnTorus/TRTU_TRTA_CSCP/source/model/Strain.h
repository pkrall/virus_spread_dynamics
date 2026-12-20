#pragma once

namespace model 
{
    // Strain: immutable, the type is fixed at construction.    
    class Strain 
    {
    public:
        // TransitionWindow: a window eithin which transitions from exposed to active,
        // active to immune, or immune to susceptible can occur. there is a method returning 
        // a bool based on transition probability for every number of steps since exposure
        class TransitionWindow
        {
            const int begin; const int end;
        };
        enum Type
        {
            X,
            Y
        };
        explicit constexpr Strain(Type type) noexcept : type(type) {}

        constexpr Type get_type() const noexcept { return type; }
        

    private:
        const Type type;
    };

} // namespace model
