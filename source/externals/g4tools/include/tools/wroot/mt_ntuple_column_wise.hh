// Copyright (C) 2010, Guy Barrand. All rights reserved.
// See the file tools.license for terms.

#ifndef tools_wroot_mt_ntuple_column_wise
#define tools_wroot_mt_ntuple_column_wise

// mt = multi-threads.

#include "base_pntuple_column_wise.hh"
#include "imt_ntuple.hh"
#include "mt_basket_add.hh"

namespace tools
{
namespace wroot
{

class mt_ntuple_column_wise : public base_pntuple_column_wise, public virtual imt_ntuple
{
    typedef base_pntuple_column_wise parent;

  protected:

    class basket_add : public mt_basket_add
    {
        typedef mt_basket_add parent;

      public:

        virtual bool add_basket(basket* a_basket)
        {  // we get ownership of a_basket.
          if (m_row_mode)
          {
            m_parallel_branch.m_parallel_baskets.push_back(a_basket);
            if (ready_to_flush_baskets(m_cols))
            {
              return flush_baskets(m_mutex, m_main_file, m_cols, m_main_branches);
            }
            return true;
          }
          else
          {
            basket::compressed_buffer data;
            if (!a_basket->prepare_write(m_main_file, data))
            {
              delete a_basket;
              return false;
            }
            m_mutex.lock();
            uint32 add_bytes, nout;
            bool status = false;
            if (m_main_branch.add_basket(m_main_file, *a_basket, add_bytes, nout, &data))
            {
              m_main_branch.set_tot_bytes(m_main_branch.tot_bytes() + add_bytes);
              m_main_branch.set_zip_bytes(m_main_branch.zip_bytes() + nout);
              status = true;
            }
            m_mutex.unlock();
            delete a_basket;
            return status;
          }
        }

      public:

        basket_add(imutex& a_mutex, ifile& a_main_file, branch& a_main_branch,
                   branch& a_parallel_branch, std::vector<icol*>& a_cols,
                   std::vector<branch*>& a_main_branches, bool a_row_mode)
          : parent(a_mutex, a_main_file, a_main_branch),
            m_parallel_branch(a_parallel_branch),
            m_cols(a_cols),
            m_main_branches(a_main_branches),
            m_row_mode(a_row_mode)
        {}

      protected:

        basket_add(const basket_add& a_from)
          : branch::iadd_basket(a_from),
            parent(a_from),
            m_parallel_branch(a_from.m_parallel_branch),
            m_cols(a_from.m_cols),
            m_main_branches(a_from.m_main_branches),
            m_row_mode(a_from.m_row_mode)
        {}
        basket_add& operator=(const basket_add&) { return *this; }

      protected:

        branch& m_parallel_branch;
        std::vector<icol*>& m_cols;
        std::vector<branch*>& m_main_branches;
        bool m_row_mode;
    };

  public:

    virtual bool add_row(imutex& a_mutex, ifile& a_main_file)
    {
      if (m_cols.empty()) return false;
      {
        tools_vforit(icol*, m_cols, it)(*it)->add();
      }
      if (m_main_branches.size() != m_cols.size())
      {
        m_out << "tools::wroot::mt_ntuple_column_wise::add_row :"
              << " m_main_branches.size() (" << m_main_branches.size() << ") != "
              << "m_cols.size() (" << m_cols.size() << ")." << std::endl;
        return false;
      }
      {
        std::vector<branch*>::const_iterator itb = m_main_branches.begin();
        tools_vforit(icol*, m_cols, it)
        {
          branch* main_branch = (*itb);
          itb++;
          basket_add _badd(a_mutex, a_main_file, *main_branch, (*it)->get_branch(), m_cols,
                           m_main_branches, m_row_mode);
          if (!(*it)->get_branch().pfill(_badd, m_nev)) return false;
        }
      }
      {
        tools_vforit(icol*, m_cols, it)(*it)->set_def();
      }
      return true;
    }
    virtual bool end_fill(imutex& a_mutex, ifile& a_main_file)
    {
      if (m_main_branches.size() != m_cols.size())
      {
        m_out << "tools::wroot::mt_ntuple_column_wise::end_fill :"
              << " m_main_branches.size() (" << m_main_branches.size() << ") != "
              << "m_cols.size() (" << m_cols.size() << ")." << std::endl;
        return false;
      }
      std::vector<branch*>::const_iterator itb = m_main_branches.begin();
      tools_vforit(icol*, m_cols, it)
      {
        branch* main_branch = (*itb);
        itb++;
        basket_add _badd(a_mutex, a_main_file, *main_branch, (*it)->get_branch(), m_cols,
                         m_main_branches, m_row_mode);
        if (!(*it)->get_branch().end_pfill(_badd)) return false;
      }
      if (m_row_mode)
      {
        size_t number;
        bool status =
          flush_remaining_baskets(number, a_mutex, a_main_file, m_cols, m_main_branches);
        if (number)
        {
          m_out << "tools::wroot::mt_ntuple_column_wise::end_fill : it remained " << number
                << " baskets not written on file." << std::endl;
          status = false;
        }
        if (!status) return false;
      }
      return end_leaves(a_mutex);
    }

  public:

    mt_ntuple_column_wise(std::ostream& a_out, bool a_byte_swap, uint32 a_compression,
                          seek a_seek_directory, std::vector<branch*>& a_main_branches,
                          const std::string& a_name, const std::string& a_title, bool a_row_mode,
                          uint32 a_nev, bool a_verbose)
      : parent(a_out, a_byte_swap, a_compression, a_seek_directory, a_name, a_title, a_verbose),
        m_main_branches(a_main_branches),
        m_row_mode(a_row_mode),
        m_nev(a_nev)
    {
      if (m_row_mode)
      {
        if (!m_nev) m_nev = 4000;  // 4000*sizeof(double) = 32000 = default basket size.
      }
      else
      {
        m_nev = 0;
      }
    }

    mt_ntuple_column_wise(std::ostream& a_out, bool a_byte_swap, uint32 a_compression,
                          seek a_seek_directory, std::vector<branch*>& a_main_branches,
                          const std::vector<uint32>& a_basket_sizes, const ntuple_booking& a_bkg,
                          bool a_row_mode, uint32 a_nev, bool a_verbose)
      : parent(a_out, a_byte_swap, a_compression, a_seek_directory, a_basket_sizes, a_bkg,
               a_verbose),
        m_main_branches(a_main_branches),
        m_row_mode(a_row_mode),
        m_nev(a_nev)
    {
      if (m_row_mode)
      {
        if (!m_nev) m_nev = 4000;
      }
      else
      {
        m_nev = 0;
      }
    }

    mt_ntuple_column_wise(std::ostream& a_out, bool a_byte_swap, uint32 a_compression,
                          seek a_seek_directory, std::vector<branch*>& a_main_branches,
                          const std::vector<uint32>& a_basket_sizes, const ntuple_booking& a_bkg,
                          bool a_verbose)
      : parent(a_out, a_byte_swap, a_compression, a_seek_directory, a_basket_sizes, a_bkg,
               a_verbose),
        m_main_branches(a_main_branches),
        m_row_mode(false),
        m_nev(0)
    {
      if (m_row_mode)
      {
        if (!m_nev) m_nev = 4000;
      }
      else
      {
        m_nev = 0;
      }
    }

    virtual ~mt_ntuple_column_wise() {}

  protected:

    mt_ntuple_column_wise(const mt_ntuple_column_wise& a_from)
      : imt_ntuple(a_from),
        parent(a_from),
        m_main_branches(a_from.m_main_branches),
        m_row_mode(a_from.m_row_mode),
        m_nev(a_from.m_nev)
    {}
    mt_ntuple_column_wise& operator=(const mt_ntuple_column_wise& a_from)
    {
      parent::operator=(a_from);
      return *this;
    }

  protected:

    static bool ready_to_flush_baskets(std::vector<icol*>& a_cols)
    {
      // return true if all parallel branches have at least one basket in their m_parallel_baskets.
      if (a_cols.empty()) return false;
      tools_vforit(icol*, a_cols, it)
      {
        branch& _branch = (*it)->get_branch();
        if (_branch.m_parallel_baskets.empty()) return false;
      }
      return true;
    }
    static bool flush_baskets(imutex& a_mutex, ifile& a_main_file, std::vector<icol*>& a_cols,
                              std::vector<branch*>& a_main_branches)
    {
      // Prepare worker-owned baskets before locking the shared file. Keep the
      // write of the whole group locked so rows from different workers stay aligned.
      std::vector<basket::compressed_buffer*> buffers;
      tools_vforit(icol*, a_cols, it)
      {
        basket* front_basket = (*it)->get_branch().m_parallel_baskets.front();
        basket::compressed_buffer* data = new basket::compressed_buffer;
        buffers.push_back(data);
        if (!front_basket->prepare_write(a_main_file, *data))
        {
          safe_clear(buffers);
          return false;
        }
        // compress_buffer may allocate much more than the compressed size.
        // Bound the memory retained while preparing the rest of the group.
        data->compact();
      }

      a_mutex.lock();
      bool status = true;
      size_t counter = 0;
      std::vector<branch*>::const_iterator itb = a_main_branches.begin();
      tools_vforit(icol*, a_cols, it)
      {
        branch& _branch = (*it)->get_branch();
        basket* _front_basket = _branch.m_parallel_baskets.front();
        branch* main_branch = (*itb);
        itb++;
        if (status)
        {
          uint32 add_bytes, nout;
          if (main_branch->add_basket(a_main_file, *_front_basket, add_bytes, nout,
                                      buffers[counter]))
          {
            main_branch->set_tot_bytes(main_branch->tot_bytes() + add_bytes);
            main_branch->set_zip_bytes(main_branch->zip_bytes() + nout);
          }
          else
          {
            status = false;
          }
        }
        _branch.m_parallel_baskets.erase(_branch.m_parallel_baskets.begin());
        delete _front_basket;
        counter++;
      }
      a_mutex.unlock();
      safe_clear(buffers);
      return status;
    }

    static bool flush_remaining_baskets(size_t& a_number, imutex& a_mutex, ifile& a_main_file,
                                        std::vector<icol*>& a_cols,
                                        std::vector<branch*>& a_main_branches)
    {
      a_number = 0;
      while (ready_to_flush_baskets(a_cols))
      {
        if (!flush_baskets(a_mutex, a_main_file, a_cols, a_main_branches)) return false;
      }
      // look for pending baskets.
      {
        tools_vforit(icol*, a_cols, it)
        {
          branch& _branch = (*it)->get_branch();
          a_number += _branch.m_parallel_baskets.size();
        }
      }
      {
        tools_vforit(icol*, a_cols, it)
        {
          branch& _branch = (*it)->get_branch();
          safe_clear(_branch.m_parallel_baskets);
        }
      }
      return true;
    }

    bool end_leaves(imutex& a_mutex) const
    {
#include "MT_SET_MAX.icc"

      std::vector<icol*>::const_iterator pit = m_cols.begin();
      tools_vforcit(branch*, m_main_branches, mit)
      {
        if ((*mit)->leaves().empty())
        {
          m_out << "tools::wroot::mt_ntuple_column_wise::end_leaves :"
                << " branch " << (*mit)->name() << " without leaf." << std::endl;
          return false;
        }

        base_leaf* _mleaf = *((*mit)->leaves().begin());
        base_leaf* _pleaf = (*pit)->get_leaf();
        pit++;  // WARNING.

        TOOLS_WROOT_MT_NTUPLE_STRING_SET_MAX
      }
#undef TOOLS_WROOT_MT_NTUPLE_STRING_SET_MAX

      return true;
    }

  protected:

    std::vector<branch*>& m_main_branches;
    bool m_row_mode;
    uint32 m_nev;
};

}  // namespace wroot
}  // namespace tools

#endif
