/*
* Author: Abha Mohapatra
* Description: 
* 1) Costs and Revenue: Calculates the minimum number of devices that is needed to break even for the manufacturing of the product.
* 2) Home Garden: Calculates the fertilizer mixing proportions to balance nutrients for a home garden.
*/

#include <iostream>
#include <cmath>

/**
* 1) Costs and Revenue
* Calculates the minimum number of devices that must be manufactured and sold to break even.
* 
* The break-even point occurs when total revenue equals total cost:
*  revenue_per_product * x  = base_cost + cost_per_product * x
* 
* Solving for x:
*  x = base_cost / (revenue_per_product - cost_per_product)
* 
* Parameters:
*  cost_per_product: Cost to manufacture one device
*  base_cost: Fixed base cost
*  revenue_per_product: Revenue earned per device
* 
* Returns:
*  Minimum number of devices needed to break even (rounded up to nearest whole number)
*/

int calculateBreakEven(double cost_per_product, double base_cost, double revenue_per_product)
{
    //Computes the break-even value
    double break_even = base_cost / (revenue_per_product - cost_per_product);
    //This is to print the output and it rounds up since partial devices can't be sold
    return static_cast<int>(std::ceil(break_even));
}

/**
* 2) Home Garden
* Computes the mixing proportions of three fertilizer ingredients such that the final mixture has equal nitrogen, phorporus, and potassium proportions.
*
* The function solves a system of linear equations derived from weighted averages of nutrient content, with the constraint:
*  M1 + M2 + M3 = 1
* 
* Parameters:
*  n1, p1, k1: Nutrient proportions in ingredient 1
*  n2, p2, k2: Nutrient proportions in ingredient 2
*  n3, p3, k3: Nutrient proportions in ingredient 3
*
* Returns:
* The required proportion of fertilizer to achieve balanced nutrients. 
*/

void calculateFertilizerMix(double n1, double p1, double k1, double n2, double p2, double k2, double n3, double p3, double k3)
{
    //Computes the mixing proportions using the derived formulas
    //Computes the M1 numerator and denominator to find M1
    double M1_numerator = k3 - n3 + (n3 - n2 + k2 - k3) * ((p3 - n3) / (n2 - n3 + p3 - p2));
    double M1_denominator = k3 - n3 + n1 - k1 + (n3 - n2 + k2 -k3) * ((n1 - n3 + p3 - p1) / (n2 - n3 + p3 - p2));
    //Computes M1
    double M1 = M1_numerator / M1_denominator;
    //Uses the M1 value to compute M2
    double M2 = ((p3 - n3 - M1) * (n1 - n3 + p3 - p1)) / (n2 - n3 + p3 - p2);
    //Uses the M1 and M2 values to compute M3
    double M3 = 1 - M1 - M2;

    //Prints output for the fertilizer mixing proportions
    std::cout << "M1: " <<M1 << std::endl;
    std::cout << "M2: " <<M2 << std::endl;
    std::cout << "M3: " <<M3 << std::endl;

    //Computes the final nutrient proportions
    double total_n = M1 * n1 + M2 * n2 + M3 * n3;
    double total_p = M1 * p1 + M2 * p2 + M3 * p3;
    double total_k = M1 * k1 + M2 * k2 + M3 * k3;

    //Prints output for the final nutrient proportions
    std::cout << "Final Nitrogen proportion: " <<total_n << std::endl;
    std::cout << "Final Phosphorus proportion: " <<total_p << std::endl;
    std::cout << "Final Potassium proportion: " <<total_k << std::endl;
}

/**
* Prompts the user for inputs and calls the functions to perform calculations for both problems.
* It calculates the break-even point for the device manufacturing, and calculates the fertilizer mixing proportions for the home garden.
*/

int main()
{
    //Costs and Revenue
    double cost_per_product;
    double base_cost;
    double revenue_per_product;
    
    //Prints header for the Costs and Revenue section
    std::cout << "=== Costs and Revenue ===" << std::endl;
    //Gathers the cost of each product from the user
    std::cout << "Enter cost per product: ";
    std::cin >> cost_per_product;

    //Gathers the base cost from the user
    std::cout << "Enter base cost: ";
    std::cin >> base_cost;

    //Gathers the revenue per product from the user
    std::cout << "Enter revenue per product: ";
    std::cin >> revenue_per_product;
    
    //Calculates the break-even point
    int break_even_devices = calculateBreakEven(cost_per_product, base_cost, revenue_per_product);
    std::cout << "Minimum number of devices to break even: " << break_even_devices << std::endl;

    //Home Garden
    double n1, p1, k1;
    double n2, p2, k2;
    double n3, p3, k3;

   //Prints header for the Home Garden section
    std::cout << "\n=== Home Garden Fertilizer Mixer ===" << std::endl;
    //Gathers nutrient proportions for ingredient 1 from the user
    std::cout << "Enter nutrient proportions for ingredient 1 (N P K): ";
    std::cin >> n1 >> p1 >> k1;

    //Gathers nutrient proportions for ingredient 2 from the user
    std::cout << "Enter nutrient proportions for ingredient 2 (N P K): ";
    std::cin >> n2 >> p2 >> k2;

    //Gathers nutrient proportions for ingredient 3 from the user
    std::cout << "Enter nutrient proportions for ingredient 3 (N P K): ";
    std::cin >> n3 >> p3 >> k3;

    //Computes the fertilizer mixing proportions
    calculateFertilizerMix(n1, p1, k1, n2, p2, k2, n3, p3, k3);

    return 0;
}