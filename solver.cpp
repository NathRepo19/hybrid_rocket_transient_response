
#include<iostream>
#include<vector>
#include<cmath>
#include<cstdio>
#include<cerrno>
#include<string>
#include<fstream>
#include<iomanip>
#include<limits>
#include<stdexcept>
#include<sstream>
#include<filesystem>


using std::cout;
using std::cin;
using std::vector; 

namespace fs = std::filesystem; 

// HELPER FUNCTIONS 


//takes in a number and spits out the ierfc value
double ierfc(double x)
{
    double x_tmp = static_cast<double>(x);
    const double inv_pi = 1.0/std::sqrt(3.14159); 
    double result = inv_pi*std::exp(-x_tmp*x_tmp) - x_tmp*std::erfc(x_tmp);
    return result; 
}


// Takes in an array and modifies it to provide the steady-state temperature distribution after pre-heating (and before regression begins)
void pre_heat_steady(vector<double>& arr,vector<double> grid_vals,double heat_in){
double sq_pi = std::sqrt(3.14159);
int n = arr.size(); 
for (int i = 0; i<n; i++){

    double ierfc_arg = heat_in*grid_vals[i]/sq_pi; 
    arr[i] = sq_pi*ierfc(ierfc_arg);

}}

//Takes in an array and, at each time-step, computes the spatial temperature distribution during pre-heating (and before regression/ignition)

void pre_heat_transient_profile(vector<double>& arr, vector<double> grid_vals,double heat_in, double current_time){

    int n = arr.size(); 
    for (int i = 0;i<n;i++){
        double ierfc_arg = grid_vals[i]/(2*pow(current_time,0.5));
        arr[i] = 2*heat_in*pow(current_time,0.5)*ierfc(ierfc_arg);  
    }
}


//Appends a column to an existing spread-sheet or creates the spreadsheet (csv) if not already present. Does NOT overwrite. Rather appends if file already present
bool appendFloatColumnToCSV(const std::string& filename, double newHeader, const vector<double>& columnData) {
    std::string tempFilename = filename + ".tmp";

    errno = 0;
    std::ifstream inFile(filename);
    if (!inFile.is_open()) {
        if (errno == ENOENT) {
            std::ofstream newFile(filename);
            if (!newFile.is_open()) {
                std::cerr << "Error: Could not create file " << filename << ".\n";
                return false;
            }
            newFile << std::setprecision(std::numeric_limits<double>::max_digits10);
            newFile << newHeader << "\n";
            for (double value : columnData) {
                newFile << value << "\n";
            }
            newFile.close();
            if (!newFile) {
                std::cerr << "Error: Failed to write file " << filename << ".\n";
                return false;
            }
            return true;
        }
        std::cerr << "Error: Could not open file " << filename << " for updating.\n";
        return false;
    }
    std::ofstream outFile(tempFilename);
    if (!outFile.is_open()) {
        std::cerr << "Error: Could not open temporary file " << tempFilename << ".\n";
        return false;
    }
    outFile << std::setprecision(std::numeric_limits<double>::max_digits10);

    std::string line;
    size_t rowIndex = 0;

    // 1. Process the header row (writes the float directly as the header)
    if (std::getline(inFile, line)) {
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        outFile << line << "," << newHeader << "\n";
    } else {
        inFile.close();
        outFile.close();
        std::remove(tempFilename.c_str());
        std::cerr << "Error: Missing CSV header.\n";
        return false;
    }

    // 2. Process the data rows
    while (std::getline(inFile, line)) {
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        
        // Skip empty trailing lines at the end of the file
        if (line.empty()) {
            continue;
        }

        if (rowIndex >= columnData.size()) {
            break;
        }
        outFile << line << "," << columnData[rowIndex] << "\n";
        
        rowIndex++;
    }

    // 3. Close files before replacing
    const bool validRows = inFile.eof() && rowIndex == columnData.size();
    inFile.close();
    outFile.close();
    if (!validRows || !outFile) {
        std::remove(tempFilename.c_str());
        std::cerr << "Error: CSV row count mismatch or failed CSV read/write.\n";
        return false;
    }

    // 4. Replace original file with the updated temporary file
    if (std::remove(filename.c_str()) != 0) {
        std::cerr << "Error: Could not delete original file.\n";
        return false;
    }
    if (std::rename(tempFilename.c_str(), filename.c_str()) != 0) {
        std::cerr << "Error: Could not rename temporary file.\n";
        return false;
    }

    return true;
}


// Writes two columns to an output csv file 

void writeTwoColumnsToCSV(
    const std::string& filename,
    const std::string& col1_name,
    const std::string& col2_name,
    const std::vector<double>& col1,
    const std::vector<double>& col2
) {
    // Open the file in the current working directory
    std::ofstream file(filename);

    if (!file.is_open()) {
        std::cerr << "Error: Could not open file " << filename << "\n";
        return;
    }

    // 1. Write the column headers
    file << col1_name << "," << col2_name << "\n";

    // 2. Find the maximum row count in case the vectors are different sizes
    size_t max_rows = std::max(col1.size(), col2.size());

    // 3. Loop through and write row by row
    for (size_t i = 0; i < max_rows; ++i) {
        if (i < col1.size()) {
            file << col1[i];
        }
        
        file << ","; // Always write the comma separator

        if (i < col2.size()) {
            file << col2[i];
        }

        file << "\n";
    }

    file.close();
}
struct TargetParams{

    double theta_1, theta_2,dx;
    double Ea_Tu, T_s_ref, T_a;
    double E_L, E_Q;
}; 

//Takes in a spatial temperature distribution array and computes the temperature spatial gradiant at the wall-surface 

double compute_T_Grad(double theta_0,double theta_1,double theta_2,double dx){
    double computed_grad = (1/(2*dx))*((-3*theta_0) +(4*theta_1) - theta_2);
    return computed_grad;  
}



double compute_R(double Ea_Ru, double T_s_ref,double T_a,double theta_0){
    const double temperature = T_a + theta_0*(T_s_ref - T_a);
    if (temperature <= 0) return std::numeric_limits<double>::quiet_NaN();
    double bracket_term = (1/T_s_ref) - (1/temperature);
    double R = exp(Ea_Ru*bracket_term);
    return R; 
}



double target_function(double theta_0, const TargetParams& p){
    double res = -compute_T_Grad(theta_0,p.theta_1,p.theta_2,p.dx) + p.E_L*compute_R(p.Ea_Tu,p.T_s_ref,p.T_a,theta_0) - p.E_Q;
    return res; 
}

template <typename Function> // Means "let the compiler figure out this type called Function from whatever I pass in."


//Spits-out the surface temperature which satisfies both the Arrhenius regression rate expression and the surface energy balance 
double bisection_root(double x1, double x2, TargetParams p, Function operation){
    const double tol = 1e-8;
    const int max_iter = 10000;
    double fx1 = operation(x1,p);
    double fx2 = operation(x2,p);
    if (!std::isfinite(x1) || !std::isfinite(x2) || x1 >= x2 ||
        !std::isfinite(fx1) || !std::isfinite(fx2)) {
        throw std::runtime_error("Bisection requires ordered, finite endpoints and finite residuals.");
    }
    if (fx1 == 0) return x1;
    if (fx2 == 0) return x2;
    if (std::signbit(fx1) == std::signbit(fx2)) {
        std::ostringstream message;
        message << "Bisection root is not bracketed: E_Q=" << p.E_Q
                << ", f(" << x1 << ")=" << fx1
                << ", f(" << x2 << ")=" << fx2;
        throw std::runtime_error(message.str());
    }
    for (int iter = 0; iter < max_iter; ++iter) {
        const double x_mid = x1 + 0.5*(x2 - x1);
        const double fx_mid = operation(x_mid,p);
        if (!std::isfinite(fx_mid)) {
            throw std::runtime_error("Bisection encountered a non-finite residual.");
        }
        if (fx_mid == 0 || fabs(x2 - x1) <= tol) return x_mid;
        if (std::signbit(fx_mid) == std::signbit(fx1)) {
            x1 = x_mid;
            fx1 = fx_mid;
        } else {
            x2 = x_mid;
        }
    }
    throw std::runtime_error("Bisection did not converge within the iteration limit.");
}

// theta=0 is ambient temperature; theta=1 is the reference temperature,
// not a lower bound. Reduced heat input can put the surface root below 1.
double surface_temperature(const TargetParams& p) {
    return bisection_root(0,5,p,target_function);
}

// On a semi-infinite domain, theta(x) = theta_s * exp(-R*x), so
// E_Q = R * (theta_s + E_L). Solve this together with the Arrhenius law.
double continuum_steady_regression(const TargetParams& p) {
    auto balance = [](double theta_s, const TargetParams& params) {
        return compute_R(params.Ea_Tu,params.T_s_ref,params.T_a,theta_s)
            * (theta_s + params.E_L) - params.E_Q;
    };
    const double theta_s = bisection_root(0,5,p,balance);
    return compute_R(p.Ea_Tu,p.T_s_ref,p.T_a,theta_s);
}


//Spits out the x-grid array

void make_grid(vector<double>& x_arr,int n,double grid_sp){
    double tmp_var;
    for (int i = 1;i<n;i++){
        tmp_var = i*grid_sp; 
        x_arr.push_back(tmp_var);

    }

}


//steady-state temperature distribution at steady-state regression when dT/dt = 0
void steady_state_regression(vector<double>& theta_arr,const vector<double>& x_arr,double R){

    // R is the steady-state regression rate. Usually, this is set to 1. 

    int sz = x_arr.size();
    double temp_var;
    theta_arr.clear();
    for (int i = 0; i< sz; i++){
        temp_var = exp(-R*x_arr[i]);
        theta_arr.push_back(temp_var);

    }

}

//spits out a vector of slopes. this is the input function to the rk4 time-march

vector<double> rk_input_function(
    vector<double> theta_arr,
    double R_new, double theta_0_new, double dx, const double far_bc)
{
    int sz = theta_arr.size();
    vector<double> theta_der(sz, NAN);

    theta_arr[0] = theta_0_new;  // Keep the existing temperature field.
    theta_arr[sz - 1] = far_bc; 
    for (int i = 1; i < sz - 1; i++) {
        theta_der[i] =
            (theta_arr[i+1] - 2*theta_arr[i] + theta_arr[i-1])
                / (dx*dx)
            + R_new * (theta_arr[i+1] - theta_arr[i-1]) / (2*dx);
    }

    return theta_der;
}

//rk4 integrator function. Takes in the prior array and spits out the temeprature distribution at t = t + dt

vector<double> rk4_integrator(vector<double> der_array, vector<double> theta_orig, double dt, TargetParams op,const double far_size_bc){

    //takes in a derivative input function and spits out the next time step t + del_t, implementing the rk4 method 

    //k1,k2,k3,k4 are all temperature increments 
    TargetParams p =op; //creating a copy of the original input set
    int sz = der_array.size(); 
    vector<double> k1(sz,NAN);
    vector<double> k2(sz,NAN);
    vector<double> k3(sz,NAN);
    vector<double> k4(sz,NAN);
    vector<double> k(sz,NAN);
    vector<double> theta_post_k1(sz,NAN);
    vector<double> theta_post_k2(sz,NAN);
    vector<double> theta_post_k3(sz,NAN);
    vector<double> theta_post_k(sz,NAN);
    double theta_0_post_k1; 
    double R_post_k1; 

    for (int i = 1; i< sz - 1;i++){
         k1[i] = dt*der_array[i];
         theta_post_k1[i] = theta_orig[i] + k1[i]/2; 

     }
     p.theta_1 = theta_post_k1[1]; 
     p.theta_2 = theta_post_k1[2]; 
     theta_0_post_k1 = surface_temperature(p); 
     R_post_k1 = compute_R(p.Ea_Tu,p.T_s_ref,p.T_a,theta_0_post_k1);

     theta_post_k1[0] = theta_0_post_k1;
     theta_post_k1[sz - 1] = far_size_bc; 
      // the function below already assigns 0 and end side values to the incoming array. So I don't need the above two statements. But still keeping it there just in case
     vector<double> post_k1_deriv = rk_input_function(theta_post_k1,R_post_k1,theta_0_post_k1,p.dx,far_size_bc); 

     for (int i = 1; i<sz - 1; i++){
        k2[i] = post_k1_deriv[i] * dt; 
        theta_post_k2[i] = theta_orig[i] + k2[i]/2; 

     }
     p.theta_1 = theta_post_k2[1];
     p.theta_2 = theta_post_k2[2]; 
     double theta_0_post_k2 = surface_temperature(p);
     double R_post_k2 = compute_R(p.Ea_Tu,p.T_s_ref,p.T_a,theta_0_post_k2); 
     theta_post_k2[0] = theta_0_post_k2; 
     theta_post_k2[sz - 1] = far_size_bc; 
    //  cout<<theta_0_post_k2<<"\n"<<R_post_k2;

     vector<double> post_k2_deriv = rk_input_function(theta_post_k2,R_post_k2,theta_0_post_k2,p.dx,far_size_bc); 
     for (int i = 1; i<sz -1 ; i++){
        k3[i] = post_k2_deriv[i]*dt; 
        theta_post_k3[i] = theta_orig[i] + k3[i]; 

     }
     p.theta_1 = theta_post_k3[1];
     p.theta_2 = theta_post_k3[2];
     double theta_0_post_k3 = surface_temperature(p); 
     double R_post_k3 = compute_R(p.Ea_Tu,p.T_s_ref,p.T_a,theta_0_post_k3); 
     theta_post_k3[0] = theta_0_post_k3; 
     theta_post_k3[sz  -1] = far_size_bc; 
     //cout<<theta_0_post_k3<<"\n"<<R_post_k3; 
     vector<double> post_k3_deriv = rk_input_function(theta_post_k3,R_post_k3,theta_0_post_k3,p.dx,far_size_bc); 
     for (int i = 1; i<sz - 1;i++){
        k4[i] = post_k3_deriv[i]*dt; 
        
        k[i] = (k1[i] + 2*k2[i] + 2*k3[i] + k4[i])/6; 

        theta_post_k[i] = theta_orig[i] + k[i]; 
        
     }

     p.theta_1 = theta_post_k[1]; 
     p.theta_2 = theta_post_k[2]; 
     double theta_0_final = surface_temperature(p); 
     //double R_final = compute_R(p.Ea_Tu,p.T_s_ref,p.T_a,theta_0_final); // stores final R at t + del_t
     
     theta_post_k[0] = theta_0_final; 
     theta_post_k[sz - 1] = far_size_bc;
     return theta_post_k; 
}

//function to delete a file. delete the existing csv to prevent appending 
void delete_file(const std::string& filename){

    if (fs::remove(filename))
    cout<<"Prior data file deleted successfully"<<"\n"; 
    else
    cout<<"No data file exists yet. This script will create data file"<<"\n"; 


}





// main implementation 
int main() try {
    delete_file("temperature_profile.csv");

    //define solver inputs
    double Eu_Tu = 15097;
    double T_a = 300;
    double T_s_ref = 620;
    double L_v = 231;
    double C = 0.37;
    double end_time = 5; //simulation end_time 
    double throttle_time = 3; //time at which the engine is throttled up/down
    double ign_EQ = 3; //the heat input to the fuel from the ignitor. Does not have to be the same as the steady-state heat input from the propellants burning.
    double throttle_ratio = 1; //multiplier to specify how much heat input (as a percentage of ignition heat input) you want to provide initially right after ignition
    double throttle_up_EQ_ratio = 0.5;//introduce throttle up at 3 s mark



    double delT = T_s_ref - T_a;
    double E_L = L_v/(delT*C);
    //imposed heat from the propellants burning 
    double E_Q = ign_EQ*throttle_ratio; // The reference state R=theta_s=1 requires E_Q = 1 + E_L.
    double E_Q_throttle_up = throttle_up_EQ_ratio*ign_EQ;
    
   
    //solver settings
    int num_nodes = 50; // The number of grids I want the domain to be divided into 
    double grid_space = 0.05; //grid spacing
    double dt = 0.001; //temporal resolution 

    vector<double> x_grid(1,0);
    vector<double> theta_sol(num_nodes,0); 


    make_grid(x_grid,num_nodes,grid_space); 

    double t_ign = 3.14159/(4*ign_EQ*ign_EQ);
    cout<<"Ignition time is"<<"\n"<<t_ign<<"s"<<"\n";

    const TargetParams steady_params = {0,0,grid_space,Eu_Tu,T_s_ref,T_a,E_L,E_Q};
    double R_steady = continuum_steady_regression(steady_params);
    cout<<"The continuum steady-state dimensionless regression rate is"
        <<"\n"<<std::setprecision(10)<<R_steady<<"\n";

    double far_bc = theta_sol[num_nodes - 1];




    int sz = x_grid.size(); 
    //start this loop when new heat input is introduced 

    appendFloatColumnToCSV("temperature_profile.csv",0,x_grid);
    //appendFloatColumnToCSV("temperature_profile.csv",-0.00,theta_sol);
    appendFloatColumnToCSV("temperature_profile.csv",-0.0,theta_sol);
    double t = 0; 
     
    
    vector<double> R_Array(1,0);
    vector<double> time_array(1,t);
    vector<double> test_grad_array; 
    int iter_count = 0; 
    double R_temp,theta_0_temp; 
    int ign_flg = 0; 
    
    while (t<end_time){
        if (theta_sol[0]<= 1 && ign_flg == 0){
            t = std::min(t+(5*dt),t_ign); 
            if (t == t_ign){
                pre_heat_steady(theta_sol,x_grid,ign_EQ); 
                appendFloatColumnToCSV("temperature_profile.csv",t,theta_sol); 
                ign_flg = 1; 
                
            }else{
             
            pre_heat_transient_profile(theta_sol,x_grid,ign_EQ,t);            
            time_array.push_back(t);
            iter_count = iter_count + 1;
            R_Array.push_back(0); 
            if (iter_count % 2 == 0)
            appendFloatColumnToCSV("temperature_profile.csv",t,theta_sol);}
        }
        else{
            if (t>throttle_time)
            E_Q = E_Q_throttle_up; 
        TargetParams ps = {theta_sol[1],theta_sol[2],grid_space,Eu_Tu,T_s_ref,T_a,E_L,E_Q};
        theta_0_temp = surface_temperature(ps); 
        R_temp = compute_R(ps.Ea_Tu,ps.T_s_ref,ps.T_a,theta_0_temp); 
        
        test_grad_array = rk_input_function(theta_sol,R_temp,theta_0_temp,ps.dx,far_bc); 
        theta_sol = rk4_integrator(test_grad_array,theta_sol,dt,ps,far_bc);
        R_Array.push_back(R_temp); 
        time_array.push_back(t);
        iter_count = iter_count + 1; 
        t = t + dt; 
        if (iter_count % 10 == 0)
        appendFloatColumnToCSV("temperature_profile.csv",t,theta_sol);}

    }
    writeTwoColumnsToCSV("regression_time_history.csv","time","regression_rate",time_array,R_Array);

    return 0;

} catch (const std::exception& error) {
    std::cerr << "Simulation stopped: " << error.what() << '\n';
    return 1;
}
