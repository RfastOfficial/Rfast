//Author: Manos Papadakis

#define ARMA_64BIT_WORD
#include <RcppArmadillo.h>
#include "system_files.h"

using namespace Rcpp;

using std::binary_search;

//[[Rcpp::export]]
List add_to_namespace(const string dir_to_export,const string dir_to_file, const bool full_paths = false){
    int which_string_has_export=0;
    List data = read_functions_and_signatures(dir_to_file,full_paths);
    List functions=data["export"];
    vector<string> newfiles=functions["functions"],s3=functions["s3"],special = functions["special"],already_exported_files;
    if(newfiles.empty()){
        stop("Warning: empty folder.\n");
    }
    vector<string> data_export=readNamespaceFile(dir_to_export,which_string_has_export);
    if(which_string_has_export==-1){
        stop("Error. can't find \"export\" function in NAMESPACE file with path \"%s\".\n",dir_to_export);
    }
    string exported_files;
    sort(newfiles.begin(),newfiles.end());
    sort(s3.begin(),s3.end());
    sort(special.begin(),special.end());

    for(auto& newfile : newfiles){
        exported_files+=newfile+',';
    }
    exported_files[exported_files.size()-1]=')';
    exported_files+="\n\n";

    // Write a second export() only when there are special exports. With none,
    // the ')' assignment overwrote the '(' of "export(" and wrote "export)",
    // which R cannot parse.
    if(!special.empty()){
        exported_files+="export(";
        for(auto& newfile : special){
            exported_files+=newfile+',';
        }
        exported_files[exported_files.size()-1]=')';
        exported_files+="\n\n";
    }

    array<string,2> s3_names;
    for(auto& newfile : s3){
        s3_names=split_words_in_half(newfile,'.');
        if(newfile[0]=='\"'){ // an einai tis morfis me "elem<-.iterator"
            s3_names[0]+='\"';
        s3_names[1].erase(s3_names[1].end()-1);
        }
        exported_files+="S3method("+s3_names[0]+","+s3_names[1]+")\n";
    }
    data_export.erase(data_export.begin() + which_string_has_export + 1,data_export.end());
    data_export[which_string_has_export]="export("+exported_files;
    writeFile(data_export,dir_to_export);

    List l;
    if(data.containsElementNamed("without export")){
        l["without export"]=data["without export"];
    }
    if(data.containsElementNamed("hidden functions")){
        l["hidden functions"]=data["hidden functions"];
    }
    return l;
}

RcppExport SEXP Rfast_add_to_namespace(SEXP dir_to_exportSEXP,SEXP dir_to_fileSEXP, SEXP full_pathsSEXP) {
    BEGIN_RCPP
    RObject __result;
    RNGScope __rngScope;
    traits::input_parameter< const string >::type dir_to_export(dir_to_exportSEXP);
    traits::input_parameter< const string >::type dir_to_file(dir_to_fileSEXP);
	traits::input_parameter<const bool>::type full_paths(full_pathsSEXP);
    __result = add_to_namespace(dir_to_export,dir_to_file, full_paths);
    return __result;
    END_RCPP
}


///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


//[[Rcpp::export]]
vector<string> remove_from_namespace(const string dir_to_export,vector<string> files_to_remove){
    int which_string_has_export=0;
    vector<string> data_export=readNamespaceFile(dir_to_export,which_string_has_export);
    if(which_string_has_export==-1){
        stop("Error. can't find \"export\" function in NAMESPACE file with path \"%s\".\n",dir_to_export);
    }
    string exported_files=data_export[which_string_has_export],which_export;
    exported_files.erase(exported_files.end()-1);
    exported_files.erase(exported_files.begin(),exported_files.begin()+7);
    if(exported_files.size()==0){
        stop("Error. NAMESPACE file doesn't have any export function.\n");
    }
    // NAMESPACE writes non-syntactic names quoted ("Elem<-") while callers pass
    // them bare, so names are compared without surrounding double quotes. A
    // quoted export used to never match and was silently left in place.
    auto unquote=[](const string& s){
        return (s.size()>=2 && s.front()=='"' && s.back()=='"') ? s.substr(1,s.size()-2) : s;
    };
    vector<string> wanted;
    for(auto& f : files_to_remove){
        wanted.push_back(unquote(f));
    }
    sort(wanted.begin(),wanted.end());
    vector<bool> removed(wanted.size(),false);
    for(auto& name : split_words(exported_files,",")){
        const string bare=unquote(name);
        auto it=std::lower_bound(wanted.begin(),wanted.end(),bare);
        if(it!=wanted.end() && *it==bare){
            removed[it-wanted.begin()]=true;
        }else{
            which_export+=name+",";
        }
    }
    // Return what the Rd documents: the requested names that were not exported
    // and so could not be removed. This used to return the names it DID remove.
    vector<string> not_removed;
    for(auto& f : files_to_remove){
        auto it=std::lower_bound(wanted.begin(),wanted.end(),unquote(f));
        if(!removed[it-wanted.begin()]){
            not_removed.push_back(f);
        }
    }
    // Removing every export left which_export empty, and writing ')' at index
    // size()-1 of an empty string was out of bounds (std::bad_alloc in
    // practice). An empty export() is a valid NAMESPACE directive.
    if(which_export.empty()){
        which_export=")";
    }else{
        which_export[which_export.size()-1]=')';
    }
    data_export[which_string_has_export]="export("+which_export;
    writeFile(data_export,dir_to_export);
    return not_removed;
}

RcppExport SEXP Rfast_remove_from_namespace(SEXP dir_to_exportSEXP,SEXP files_to_removeSEXP) {
    BEGIN_RCPP
    RObject __result;
    RNGScope __rngScope;
    traits::input_parameter< const string >::type dir_to_export(dir_to_exportSEXP);
    traits::input_parameter< vector<string> >::type files_to_remove(files_to_removeSEXP);
    __result = remove_from_namespace(dir_to_export,files_to_remove);
    return __result;
    END_RCPP
}
