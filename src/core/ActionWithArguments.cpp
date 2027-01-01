/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2011-2026 The plumed team
   (see the PEOPLE file at the root of the distribution for a list of names)

   See http://www.plumed.org for more information.

   This file is part of plumed, version 2.

   plumed is free software: you can redistribute it and/or modify
   it under the terms of the GNU Lesser General Public License as published by
   the Free Software Foundation, either version 3 of the License, or
   (at your option) any later version.

   plumed is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU Lesser General Public License for more details.

   You should have received a copy of the GNU Lesser General Public License
   along with plumed.  If not, see <http://www.gnu.org/licenses/>.
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ */
#include "ActionWithArguments.h"
#include "ActionWithValue.h"
#include "ActionAtomistic.h"
#include "ActionForInterface.h"
#include "ActionWithVector.h"
#include "ActionWithVirtualAtom.h"
#include "ActionShortcut.h"
#include "PlumedMain.h"
#include "ActionSet.h"
#include <iostream>
#include <regex>
#include <unordered_set>

namespace PLMD {

void ActionWithArguments::registerKeywords(Keywords& keys) {
//  keys.reserve("numbered","ARG","the input for this action is the scalar output from one or more other actions. The particular scalars that you will use "
//               "are referenced using the label of the action. If the label appears on its own then it is assumed that the Action calculates "
//               "a single scalar value.  The value of this scalar is thus used as the input to this new action.  If * or *.* appears the "
//               "scalars calculated by all the proceeding actions in the input file are taken.  Some actions have multi-component outputs and "
//               "each component of the output has a specific label.  For example a \\ref DISTANCE action labelled dist may have three components "
//               "x, y and z.  To take just the x component you should use dist.x, if you wish to take all three components then use dist.*."
//               "More information on the referencing of Actions can be found in the section of the manual on the PLUMED \\ref Syntax.  "
//               "Scalar values can also be "
//               "referenced using POSIX regular expressions as detailed in the section on \\ref Regex. To use this feature you you must compile "
//               "PLUMED with the appropriate flag.");
}

void ActionWithArguments::parseArgumentList(const std::string&key,std::vector<Value*>&arg) {
  if( keywords.getArgumentType(key).length()==0 ) {
    warning("keyword " + key + " for reading arguments is registered using Keyword::add rather than Keyword::addInputKeyword.  The keyword will thus not appear in the correct place in the manual");
  }
  std::string def;
  std::vector<std::string> c;
  arg.clear();
  parseVector(key,c);
  if( c.size()==0 && (keywords.style(key,"compulsory") || keywords.style(key,"hidden")) ) {
    if( keywords.getDefaultValue(key,def) ) {
      c.push_back( def );
    } else {
      return;
    }
  }
  interpretArgumentList(c,plumed.getActionSet(),this,arg);
}

bool ActionWithArguments::parseArgumentList(const std::string&key,int i,std::vector<Value*>&arg) {
  if( keywords.getArgumentType(key).length()==0 ) {
    warning("keyword " + key + " for reading argument is registered using Keyword::add rather than Keyword::addInputKeyword.  The keyword will thus not appear in the correct place in the manual");
  }
  std::vector<std::string> c;
  arg.clear();
  if(parseNumberedVector(key,i,c)) {
    interpretArgumentList(c,plumed.getActionSet(),this,arg);
    return true;
  } else {
    return false;
  }
}

// True if readact cannot use v because not all the elements of v are computed (the action that computes v uses a mask)
static bool maskedValueNotAllowed( const Action* readact, Value* v ) {
  if( v->getRank()==0 ) {
    return false;
  }
  if( readact->keywords.exists("MASKED_INPUT_ALLOWED") || readact->keywords.exists("IS_SHORTCUT") || readact->keywords.exists("MASK") ) {
    return false;
  }
  ActionWithVector* av=dynamic_cast<ActionWithVector*>( v->getPntrToAction() );
  return av && av->getNumberOfMasks()>=0;
}

void ActionWithArguments::interpretArgumentList(const std::vector<std::string>& c, const ActionSet& as, Action* readact, std::vector<Value*>&arg) {
  // ARG=* and ARG=*.* take the values of all the actions, including the ones that the shortcuts create.
  // The values that this action cannot use (a type it does not accept, or a vector of which only some elements
  // are computed, e.g. the strand pairs of PARABETARMSD with STRANDS_CUTOFF) are left out, so that e.g.
  // PRINT ARG=* works as in previous versions.
  unsigned nskipped=0;
  auto addFromWildcard=[&]( Value* v ) {
    if( !readact->keywords.checkArgumentType( v->getRank(), v->hasDerivatives() ) || maskedValueNotAllowed( readact, v ) ) {
      nskipped++;
      return;
    }
    arg.push_back(v);
  };
  for(unsigned i=0; i<c.size(); i++) {
    // is a regex? then just interpret it. The signal is ()
    if(!c[i].compare(0,1,"(")) {
      unsigned l=c[i].length();
      if(!c[i].compare(l-1,1,")")) {
        // start regex parsing
        bool found_something=false;
        // take the string enclosed in quotes and put in round brackets
        std::string myregex=c[i];
        std::vector<ActionWithValue*> all=as.select<ActionWithValue*>();
        if( all.empty() ) {
          readact->error("your input file is not telling plumed to calculate anything");
        }

        try {
          std::regex txt_regex(myregex,std::regex::extended);
          plumed_massert(txt_regex.mark_count()==1,"I can parse with only one subexpression");
          for(unsigned j=0; j<all.size(); j++) {
            std::vector<std::string> ss=all[j]->getComponentsVector();
            for(unsigned  k=0; k<ss.size(); ++k) {
              if(std::regex_match(ss[k],txt_regex)) {
                arg.push_back(all[j]->copyOutput(ss[k]));
                found_something=true;
              }
            }
          }
        } catch(std::regex_error & e) {
          plumed_error()<<"Error parsing regular expression: "<<e.what();
        }
        if(!found_something) {
          plumed_error()<<"There isn't any action matching your regex " << myregex;
        }
      } else {
        plumed_merror("did you want to use regexp to input arguments? enclose it between two round braces (...) with no spaces!");
      }
    } else {
      std::size_t dot=c[i].find_first_of('.');
      std::string a=c[i].substr(0,dot);
      std::string name=c[i].substr(dot+1);
      if(c[i].find(".")!=std::string::npos) {   // if it contains a dot:
        if(a=="*" && name=="*") {
          // Take all values from all actions
          std::vector<ActionWithValue*> all=as.select<ActionWithValue*>();
          if( all.empty() ) {
            readact->error("your input file is not telling plumed to calculate anything");
          }
          for(unsigned j=0; j<all.size(); j++) {
            plumed_assert(all[j]); // needed for following calls, see #1046
            ActionForInterface* ap=all[j]->castToActionForInterface();
            if( ap ) {
              continue;
            }
            for(unsigned k=0; k<all[j]->getNumberOfComponents(); ++k) {
              addFromWildcard(all[j]->copyOutput(k));
            }
          }
        } else if ( name=="*") {
          unsigned carg=arg.size();
          // Take all the values from an action with a specific name
          ActionShortcut* shortcut=as.getShortcutActionWithLabel(a);
          if( shortcut ) {
            shortcut->interpretDataLabel( a + "." + name, readact, arg );
          }
          if( arg.size()==carg ) {
            // Take all the values from an action with a specific name
            ActionWithValue* action=as.selectWithLabel<ActionWithValue*>(a);
            if(!action) {
              std::string str=" (hint! the actions with value in this ActionSet are: ";
              str+=as.getLabelList<ActionWithValue*>()+")";
              readact->error("cannot find action named " + a + str);
            }
            if( action->getNumberOfComponents()==0 ) {
              readact->error("found " + a +".* indicating use all components calculated by action with label " + a + " but this action has no components");
            }
            for(unsigned k=0; k<action->getNumberOfComponents(); ++k) {
              arg.push_back(action->copyOutput(k));
            }
          }
        } else if ( a=="*" ) {
          std::vector<ActionShortcut*> shortcuts=as.select<ActionShortcut*>();
          // Take components from all actions with a specific name
          std::vector<ActionWithValue*> all=as.select<ActionWithValue*>();
          if( all.empty() ) {
            readact->error("your input file is not telling plumed to calculate anything");
          }
          unsigned carg=arg.size();
          for(unsigned j=0; j<shortcuts.size(); ++j) {
            shortcuts[j]->interpretDataLabel( shortcuts[j]->getShortcutLabel() + "." + name, readact, arg );
          }
          unsigned nval=0;
          for(unsigned j=0; j<all.size(); j++) {
            std::string flab;
            flab=all[j]->getLabel() + "." + name;
            if( all[j]->exists(flab) ) {
              arg.push_back(all[j]->copyOutput(flab));
              nval++;
            }
          }
          if(nval==0 && arg.size()==carg) {
            readact->error("found no actions with a component called " + name );
          }
        } else {
          // Take values with a specific name
          ActionWithValue* action=as.selectWithLabel<ActionWithValue*>(a);
          ActionShortcut* shortcut=as.getShortcutActionWithLabel(a);
          if( !shortcut && !action ) {
            std::string str=" (hint! the actions with value in this ActionSet are: ";
            str+=as.getLabelList<ActionWithValue*>()+")";
            readact->error("cannot find action named " + a +str);
          } else if( action && action->exists(c[i]) ) {
            arg.push_back(action->copyOutput(c[i]));
          } else if( shortcut ) {
            unsigned narg=arg.size();
            shortcut->interpretDataLabel( a + "." + name, readact, arg );
            if( arg.size()==narg ) {
              readact->error("found no element in " + a + " with label " + name );
            }
          } else {
            std::string str=" (hint! the components in this actions are: ";
            str+=action->getComponentsList()+")";
            readact->error("action " + a + " has no component named " + name + str);
          }
        }
      } else {    // if it doesn't contain a dot
        if(c[i]=="*") {
          // Take all values from all actions
          std::vector<ActionWithValue*> all=as.select<ActionWithValue*>();
          if( all.empty() ) {
            readact->error("your input file is not telling plumed to calculate anything");
          }
          for(unsigned j=0; j<all.size(); j++) {
            plumed_assert(all[j]); // needed for following calls, see #1046
            ActionWithVirtualAtom* av=all[j]->castToActionWithVirtualAtom();
            if( av ) {
              continue;
            }
            ActionForInterface* ap=all[j]->castToActionForInterface();
            if( ap && all[j]->getName()!="ENERGY" ) {
              continue;
            }
            for(unsigned k=0; k<all[j]->getNumberOfComponents(); ++k) {
              addFromWildcard(all[j]->copyOutput(k));
            }
          }
        } else {
          ActionWithValue* action=as.selectWithLabel<ActionWithValue*>(c[i]);
          if(!action) {
            std::string str=" (hint! the actions with value in this ActionSet are: ";
            str+=as.getLabelList<ActionWithValue*>()+")";
            readact->error("cannot find action named " + c[i] + str );
          }
          if( !(action->exists(c[i])) ) {
            std::string str=" (hint! the components in this actions are: ";
            str+=action->getComponentsList()+")";
            readact->error("action " + c[i] + " has no component named " + c[i] +str);
          };
          arg.push_back(action->copyOutput(c[i]));
        }
      }
    }
  }
  if( nskipped>0 ) {
    readact->log.printf("  %u values selected with * are not used: this action cannot use their type, or not all their elements are computed\n", nskipped);
  }
  for(unsigned i=0; i<arg.size(); ++i) {
    if( !readact->keywords.checkArgumentType( arg[i]->getRank(), arg[i]->hasDerivatives() ) ) {
      std::string type;
      if( arg[i]->getRank()>0 && arg[i]->hasDerivatives() ) {
        type = "function on a grid";
      } else if( arg[i]->getRank()==0 ) {
        type = "scalar";
      } else if( arg[i]->getRank()==1 ) {
        type = "vector";
      } else if( arg[i]->getRank()==2 ) {
        type = "matrix";
      } else {
        type = "value of rank " + std::to_string(arg[i]->getRank());
      }
      std::string accepted;
      for(const auto & kw : readact->keywords.getArgumentKeys() ) {
        accepted += " " + kw + " (" + readact->keywords.getArgumentType(kw) + ")";
      }
      readact->error("argument " + arg[i]->getName() + " is a " + type + ", which is not accepted by " + readact->getName() + ". Accepted types:" + accepted );
    }
  }
  if( readact->keywords.exists("MASKED_INPUT_ALLOWED") || readact->keywords.exists("IS_SHORTCUT") || readact->keywords.exists("MASK") ) {
    return;
  }
  for(unsigned i=0; i<arg.size(); ++i) {
    if( maskedValueNotAllowed( readact, arg[i] ) ) {
      readact->error("cannot use argument " + arg[i]->getName() + " in input as not all elements are computed");
    }
  }
}

void ActionWithArguments::requestArguments(const std::vector<Value*> &arg) {
  plumed_massert(!lockRequestArguments,"requested argument list can only be changed in the prepare() method");
  arguments=arg;
  clearDependencies();
  std::string fullname;
  std::string argName;
  for(unsigned i=0; i<arguments.size(); i++) {
    fullname=arguments[i]->getName();
    if(fullname.find(".")!=std::string::npos) {
      std::size_t dot=fullname.find_first_of('.');
      argName=fullname.substr(0,dot);
    } else {
      argName=fullname;
    }
    ActionWithValue* action=plumed.getActionSet().selectWithLabel<ActionWithValue*>(argName);
    plumed_massert(action,"cannot find action named (in requestArguments - this is weird)" + argName);
    addDependency(action);
  }
  ActionWithValue* av=dynamic_cast<ActionWithValue*>(this);
  if(av) {
    av->firststep=true;
  }
}

void ActionWithArguments::requestExtraDependencies(const std::vector<Value*> &extra) {
  plumed_massert(!lockRequestArguments,"requested argument list can only be changed in the prepare() method");
  std::string fullname;
  std::string argName;
  for(unsigned i=0; i<extra.size(); i++) {
    fullname=extra[i]->getName();
    if(fullname.find(".")!=std::string::npos) {
      std::size_t dot=fullname.find_first_of('.');
      argName=fullname.substr(0,dot);
    } else {
      argName=fullname;
    }
    ActionWithValue* action=plumed.getActionSet().selectWithLabel<ActionWithValue*>(argName);
    plumed_massert(action,"cannot find action named (in requestArguments - this is weird)" + argName);
    addDependency(action);
  }
}

ActionWithArguments::ActionWithArguments(const ActionOptions&ao):
  Action(ao),
  lockRequestArguments(false) {
  if( getKeywords().exists("ARG") ) {
    std::vector<Value*> arg;
    parseArgumentList("ARG",arg);

    if(!arg.empty()) {
      log.printf("  with arguments : \n");
      for(unsigned i=0; i<arg.size(); i++) {
        if( arg[i]->hasDerivatives() && arg[i]->getRank()>0 ) {
          log.printf(" function on grid with label %s \n",arg[i]->getName().c_str());
        } else if( arg[i]->getRank()==2 ) {
          log.printf("   matrix with label %s \n",arg[i]->getName().c_str());
        } else if( arg[i]->getRank()==1 ) {
          log.printf("   vector with label %s \n",arg[i]->getName().c_str());
        } else if( arg[i]->getRank()==0 ) {
          log.printf("   scalar with label %s \n",arg[i]->getName().c_str());
        } else {
          error("type of argument does not make sense");
        }
      }
    }
    requestArguments(arg);
  }
}

void ActionWithArguments::calculateNumericalDerivatives( ActionWithValue* a ) {
  if(!a) {
    a=castToActionWithValue();
    plumed_massert(a,"cannot compute numerical derivatives for an action without values");
  }

  const size_t nval=a->getNumberOfComponents();
  const size_t npar=arguments.size();
  std::vector<double> value (nval*npar);
  for(unsigned i=0; i<npar; i++) {
    double arg0=arguments[i]->get();
    arguments[i]->set(arg0+std::sqrt(epsilon));
    a->calculate();
    arguments[i]->set(arg0);
    for(unsigned j=0; j<nval; j++) {
      value[i*nval+j]=a->getOutputQuantity(j);
    }
  }
  a->calculate();
  a->clearDerivatives();
  for(unsigned j=0; j<nval; j++) {
    Value* v=a->copyOutput(j);
    if( v->hasDerivatives() )
      for(unsigned i=0; i<npar; i++) {
        v->addDerivative(i,(value[i*nval+j]-a->getOutputQuantity(j))/std::sqrt(epsilon));
      }
  }
}

Value* ActionWithArguments::findNotCalculated( Value* arg, std::set<Value*>& checked ) {
  ActionWithValue* action=arg->getPntrToAction();
  if( !action || arg->isConstant() || !checked.insert(arg).second ) {
    return nullptr;
  }
  if( arg->isAverage() ) {
    // collected over the trajectory: it does not matter if the last step is not one of those collected
    return nullptr;
  }
  if( arg->calculateOnUpdate() ) {
    // calculated now from an average, and maybe also from values that are not averages
    const ActionWithArguments* aa=action->castToActionWithArguments();
    if( aa ) {
      for(const auto & a : aa->arguments) {
        Value* wrong=findNotCalculated( a, checked );
        if( wrong ) {
          return wrong;
        }
      }
    }
    return nullptr;
  }
  return action->calculatedAtThisStep() ? nullptr : arg;
}

void ActionWithArguments::checkArgumentsAreCalculated() const {
  std::set<Value*> checked;
  for(const auto & arg : arguments) {
    Value* wrong=findNotCalculated( arg, checked );
    if( wrong ) {
      error("the value " + wrong->getName() + (wrong==arg ? "" : ", used by " + arg->getName() + ",") + " was not calculated at the last step. "
            "At the end of the run (e.g. with STRIDE=0, the default) only the values that are collected or averaged over the trajectory "
            "(e.g. with COLLECT or HISTOGRAM), or used at the last step by another action, can be written. Use STRIDE to write an instantaneous value");
    }
  }
}

double ActionWithArguments::getProjection(unsigned i,unsigned j)const {
  plumed_massert(i<arguments.size()," making projections with an index which  is too large");
  plumed_massert(j<arguments.size()," making projections with an index which  is too large");
  const Value* v1=arguments[i];
  const Value* v2=arguments[j];
  return Value::projection(*v1,*v2);
}

void ActionWithArguments::addForcesOnArguments( const unsigned& argstart, const std::vector<double>& forces, unsigned& ind ) {
  unsigned nargs=arguments.size();
  const ActionWithVector* av=dynamic_cast<const ActionWithVector*>( this );
  if( av && av->getNumberOfMasks()>0 ) {
    nargs=nargs-av->getNumberOfMasks();
  }
  for(unsigned i=0; i<nargs; ++i) {
    ind += arguments[i]->addForces(View(&forces[ind],forces.size()-ind));
  }
}

void ActionWithArguments::setGradients( Value* myval, unsigned& start ) const {
  if( !myval->hasDeriv ) {
    return;
  }
  plumed_assert( myval->getRank()==0 );

  bool scalar=true;
  for(unsigned i=0; i<arguments.size(); ++i ) {
    if( arguments[i]->getRank()!=0 ) {
      scalar=false;
      break;
    }
  }
  if( !scalar ) {
    bool constant=true;
    for(unsigned i=0; i<arguments.size(); ++i ) {
      if( !arguments[i]->isConstant() ) {
        constant=false;
        break;
      } else {
        start += arguments[i]->getNumberOfValues();
      }
    }
    if( !constant ) {
      error("cannot set gradient as unable to handle non-constant actions that take vectors/matrices/grids in input");
    }
  }
  // Now pass the gradients
  for(unsigned i=0; i<arguments.size(); ++i ) {
    arguments[i]->passGradients( myval->getDerivative(i), myval->gradients );
  }
}

namespace {
/// True if a constant value is calculated from data of the atoms (e.g. the masses), that
/// are known only from the first step: by the action that calculates it, or by any of the
/// actions it takes its arguments from. visited holds the values already checked (with
/// result false), so that each value is checked once also when arguments are shared
bool constantDependsOnAtoms( Value* value, std::unordered_set<const Value*>& visited ) {
  if( !visited.insert( value ).second ) {
    return false;
  }
  auto * ptr=value->getPntrToAction();
  plumed_assert(ptr); // needed for following calls, see #1046
  ActionAtomistic* aa=ptr->castToActionAtomistic();
  if( aa ) {
    ActionWithVector* awvec=dynamic_cast<ActionWithVector*>( ptr );
    if( !awvec || aa->getNumberOfAtoms()>0 ) {
      return true;
    }
  }
  ActionWithArguments* awa=ptr->castToActionWithArguments();
  if( awa ) {
    for(unsigned i=0; i<awa->getNumberOfArguments(); ++i) {
      Value* arg=awa->getPntrToArgument(i);
      if( arg->isConstant() && constantDependsOnAtoms( arg, visited ) ) {
        return true;
      }
    }
  }
  return false;
}
}

bool ActionWithArguments::calculateConstantValues( const bool& haveatoms ) {
  ActionWithValue* awval = castToActionWithValue();
  if( !awval || arguments.size()==0 ) {
    return false;
  }
  const auto* atomistic=castToActionAtomistic();
  if( atomistic && atomistic->getNumberOfAtoms()>0 ) {
    // The requested atom data can vary even when every argument is constant.
    return false;
  }
  bool constant = true, atoms=false;
  std::unordered_set<const Value*> visited;
  for(unsigned i=0; i<arguments.size(); ++i) {
    if( !arguments[i]->isConstant() ) {
      constant=false;
      break;
    }
    // the values of the atoms are not known at startup: also when they are used through other actions
    if( !atoms && constantDependsOnAtoms( arguments[i], visited ) ) {
      atoms=true;
    }
  }
  if( constant ) {
    // Set everything constant first as we need to set the shape
    for(unsigned i=0; i<awval->getNumberOfComponents(); ++i) {
      (awval->copyOutput(i))->setConstant();
    }
    if( !haveatoms ) {
      log.printf("  values stored by this action are computed during startup and stay fixed during the simulation\n");
    }
    if( atoms ) {
      return haveatoms;
    }
  }
  // Now do the calculation and store the values if we don't need anything from the atoms
  if( constant && !haveatoms ) {
    plumed_assert( !atoms );
    activate();
    calculate();
    deactivate();
    for(unsigned i=0; i<awval->getNumberOfComponents(); ++i) {
      unsigned nv = awval->copyOutput(i)->getNumberOfValues();
      log.printf("  %d values stored in component labelled %s are : ", nv, (awval->copyOutput(i))->getName().c_str() );
      for(unsigned j=0; j<nv; ++j) {
        log.printf(" %f", (awval->copyOutput(i))->get(j) );
      }
      log.printf("\n");
    }
  }
  return constant;
}

}
