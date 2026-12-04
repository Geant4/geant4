// Copyright (C) 2010, Guy Barrand. All rights reserved.
// See the file tools.license for terms.

#ifndef tools_wroot_basket
#define tools_wroot_basket

#include "../cmemT.hh"
#include "buffer.hh"
#include "ibo.hh"
#include "key.hh"

namespace tools
{
namespace wroot
{

class basket : public virtual ibo, public key
{
    typedef key parent;

  public:

    static const std::string& s_class()
    {
      static const std::string s_v("tools::wroot::basket");
      return s_v;
    }

  public:  // ibo

    virtual const std::string& store_cls() const
    {
      static const std::string s_v("TBasket");
      return s_v;
    }
    virtual bool stream(buffer& a_buffer) const
    {
      // in principle we pass here only for the last basket
      // of a branch when it is streamed from branch::stream().

      // We pass also here in the case of filling "tree in a tree" (MEMPHYS sim).

      // some consitency checks :
      // G.Barrand : the below test is "too much". Someone
      //            may have to write a tree (and then a basket)
      //            which had been never filled.
      //            Moreover with the today branch code, a
      //              basket.write_on_file()
      //            happens only in a branch.fill() that deletes
      //            the basket just after the call.
      if (m_seek_key)
      {
        m_out << "tools::wroot::basket::stream :"
              << " m_seek_key is not null (" << m_seek_key << ")." << std::endl;
        return false;
      }
      if (m_last)
      {
        m_out << "tools::wroot::basket::stream :"
              << " m_last is not null." << std::endl;
        return false;
      }
      if (!m_entry_offset && !m_nev_buf_size)
      {
        m_out << "tools::wroot::basket::stream :"
              << " m_entry_offset is null." << std::endl;
        return false;
      }

      {
        uint32 _last = m_data.length() + m_key_length;
        if (_last > m_last)
        {
          const_cast<basket&>(*this).m_last = _last;
        }
      }
      if (m_last > m_buf_size)
      {
        const_cast<basket&>(*this).m_buf_size = m_last;
      }

      char flag = m_entry_offset ? 11 : 12;
      if (m_displacement) flag += 40;
      if (!_stream_header(a_buffer, m_verbose, flag)) return false;

      if (m_entry_offset && m_nev)
      {
        if (!a_buffer.write_array(m_entry_offset, m_nev)) return false;
        if (m_displacement)
        {
          if (!a_buffer.write_array(m_displacement, m_nev)) return false;
        }
      }

      if (m_data.to_displace())
      {
        if (!const_cast<basket&>(*this).m_data.displace_mapped(m_key_length))
        {
          m_out << "tools::wroot::basket::stream :"
                << " m_data.displace_mapped() failed." << std::endl;
          return false;
        }
      }

      buffer bref(m_out, a_buffer.byte_swap(), 256);
      if (!_stream_header(bref, m_verbose)) return false;  // then header stored twice !
      if (!bref.write_fast_array(m_data.buf(), m_data.length())) return false;
      if (!a_buffer.write_fast_array(bref.buf(), bref.length())) return false;

      return true;
    }

  public:

    basket(std::ostream& a_out, bool a_byte_swap, seek a_seek_directory,
           const std::string& a_object_name, const std::string& a_object_title,
           const std::string& a_object_class, uint32 a_basket_size, bool a_verbose,
           uint32 a_entry_size = 0)
      : parent(a_out, a_seek_directory, a_object_name, a_object_title, a_object_class),
        m_verbose(a_verbose),
        m_data(a_out, a_byte_swap, a_basket_size),
        m_nev_buf_size(a_entry_size ? a_entry_size : 1000),
        m_nev(0),
        m_last(0),
        m_entry_offset(0),
        m_displacement(0)
    {
      if (m_version > big_file_version_tag())
      {}
      else
      {
        // G.Barrand : April 2016 : WARNING : this is a change in the ROOT/IO format compared to
        // CERN-ROOT/4.x : We follow the logic found on CERN-ROOT/5.x that enforces "+1000" on all
        // baskets.
        m_version += big_file_version_tag();
      }

      m_key_length = header_record_size(m_version);
      initialize_zero();

      if (!a_entry_size && m_nev_buf_size)
      {
        m_entry_offset = new int[m_nev_buf_size];
        {
          for (uint32 i = 0; i < m_nev_buf_size; i++)
            m_entry_offset[i] = 0;
        }
      }
    }
    virtual ~basket()
    {
      delete[] m_entry_offset;
      delete[] m_displacement;
      m_entry_offset = 0;
      m_displacement = 0;
    }

  protected:

    basket(const basket& a_from)
      : ibo(a_from),
        parent(a_from),
        m_verbose(a_from.m_verbose),
        m_data(m_out, a_from.m_data.byte_swap(), 256),
        m_nev_buf_size(a_from.m_nev_buf_size),
        m_nev(a_from.m_nev),
        m_last(a_from.m_last),
        m_entry_offset(0),
        m_displacement(0)
    {}
    basket& operator=(const basket& a_from)
    {
      parent::operator=(a_from);
      m_nev_buf_size = a_from.m_nev_buf_size;
      m_nev = a_from.m_nev;
      m_last = a_from.m_last;
      return *this;
    }

  public:

    const buffer& datbuf() const { return m_data; }
    buffer& datbuf() { return m_data; }

    const int* entry_offset() const { return m_entry_offset; }
    int* entry_offset() { return m_entry_offset; }

    const int* displacement() const { return m_displacement; }
    int* displacement() { return m_displacement; }

    uint32 nev_buf_size() const { return m_nev_buf_size; }
    uint32 nev() const { return m_nev; }
    uint32 last() const { return m_last; }

    void set_nev(uint32 a_last, uint32 a_nev_buf_size, uint32 a_nev, const int* a_entry_offset,
                 const int* a_displacement)
    {
      // used in mpi_create_basket.
      m_last = a_last;
      m_nev_buf_size = a_nev_buf_size;
      m_nev = a_nev;
      delete[] m_entry_offset;
      m_entry_offset = 0;
      delete[] m_displacement;
      m_displacement = 0;

      if (a_entry_offset && m_nev_buf_size)
      {
        m_entry_offset = new int[m_nev_buf_size];
        for (uint32 i = 0; i < m_nev; i++)
          m_entry_offset[i] = a_entry_offset[i];
      }

      if (a_displacement && m_nev_buf_size)
      {
        m_displacement = new int[m_nev_buf_size];
        for (uint32 i = 0; i < m_nev; i++)
          m_displacement[i] = a_displacement[i];
      }
    }

    void set_fixed_entry_size(uint32 a_size)
    {
      // Called only for an empty basket, before filling or streaming it.
      // Without an offset table, fNevBufSize stores the entry width in bytes.
      delete[] m_entry_offset;
      m_entry_offset = 0;
      m_nev_buf_size = a_size;
    }

    bool update(uint32 a_offset)
    {
      if (m_entry_offset)
      {
        if ((m_nev + 1) >= m_nev_buf_size)
        {  // for the +1, we follow CERN-ROOT/TBasket logic that wants to store
           // nev+1 elements for m_entry_offset in the write_on_file() method.
          uint32 newsize = max_of<uint32>(10, 2 * m_nev_buf_size);
          if (!cmem_realloc<int>(m_entry_offset, newsize, m_nev_buf_size, true))
          {
            m_out << "tools::wroot::basket::update : realloc failed." << std::endl;
            return false;
          }
          if (m_displacement)
          {
            if (!cmem_realloc<int>(m_displacement, newsize, m_nev_buf_size, true))
            {
              m_out << "tools::wroot::basket::update : realloc failed." << std::endl;
              return false;
            }
          }
          m_nev_buf_size = newsize;
        }
        m_entry_offset[m_nev] = (int)a_offset;
      }
      m_nev++;
      return true;
    }

    class compressed_buffer
    {
      public:

        compressed_buffer() : data(0), size(0), owner(false) {}
        ~compressed_buffer()
        {
          if (owner) delete[] data;
        }

        void compact()
        {
          if (!owner) return;
          char* copy = new char[size];
          ::memcpy(copy, data, size);
          delete[] data;
          data = copy;
        }

        char* data;
        uint32 size;
        bool owner;

      private:

        compressed_buffer(const compressed_buffer&);
        compressed_buffer& operator=(const compressed_buffer&);
    };

    bool prepare_write(ifile& a_file, compressed_buffer& a_buffer)
    {
      // Finalize and compress this basket without changing shared file state.
      // The file compression settings must remain unchanged during filling.
      // NOTE : m_data does not contain the key at its head.
      //       At this point m_seek_key should be 0.

      if (m_seek_key)
      {
        m_out << "tools::wroot::basket::write_on_file :"
              << " m_seek_key should be 0 (" << m_seek_key << ")." << std::endl;
        return false;
      }

      if (m_version > big_file_version_tag())
      {}
      else
      {
        m_out << "tools::wroot::basket::write_on_file : "
              << " we should not pass here (1)." << std::endl;
        return false;
      }

      // Transfer m_entry_offset table at the end of fBuffer. Offsets to fBuffer
      // are transformed in entry length to optimize compression algorithm.
      m_last = m_key_length + m_data.length();
      if (m_entry_offset)
      {
        if (!m_data.write_array<int>(m_entry_offset, m_nev + 1))
        {  // for the +1 we follow CERN-ROOT/TBasket logic.
          delete[] m_entry_offset;
          m_entry_offset = 0;
          return false;
        }
        delete[] m_entry_offset;
        m_entry_offset = 0;
        if (m_displacement)
        {
          if (!m_data.write_array<int>(m_displacement, m_nev + 1))
          {
            delete[] m_displacement;
            m_displacement = 0;
            return false;
          }
          delete[] m_displacement;
          m_displacement = 0;
        }
      }

      m_object_size = m_data.length();  // uncompressed size.

      if (!m_data.displace_mapped(m_key_length)) return false;

      a_file.compress_buffer(m_data, a_buffer.data, a_buffer.size, a_buffer.owner);
      return true;
    }

    bool write_on_file(ifile& a_file, uint16 a_cycle, uint32& a_nbytes)
    {
      a_nbytes = 0;
      compressed_buffer data;
      if (!prepare_write(a_file, data)) return false;
      return write_on_file(a_file, a_cycle, a_nbytes, data);
    }

    bool write_on_file(ifile& a_file, uint16 a_cycle, uint32& a_nbytes,
                       const compressed_buffer& a_buffer)
    {
      // Allocate the file position and write the prepared basket.
      // MT callers must hold the file mutex here.
      a_nbytes = 0;
      m_cycle = a_cycle;
      uint32 klen = a_buffer.size;

      if (!initialize(a_file, klen))
      {  // it will do a m_seek_key = a_file.END() and then a_file.set_END(...)
        m_out << "tools::wroot::basket::write_on_file :"
              << " initialize() failed." << std::endl;
        return false;
      }

      // write header of the key :
      {
        buffer bref(m_out, a_file.byte_swap(), 256);
        if (!_stream_header(bref, a_file.verbose())) return false;
        if (bref.length() != m_key_length)
        {
          m_out << "tools::wroot::basket::write_on_file :"
                << " key len anomaly " << bref.length() << " m_key_length " << m_key_length
                << std::endl;
          return false;
        }
        ::memcpy(m_buffer, bref.buf(), m_key_length);
      }

      ::memcpy(m_buffer + m_key_length, a_buffer.data, klen);

      uint32 nbytes;
      if (!parent::write_file(a_file, nbytes)) return false;

      m_data.pos() = m_data.buf();  // empty m_data.

      a_nbytes = m_key_length + klen;
      return true;
    }

  protected:

    uint32 header_record_size(uint32 a_version) const
    {
      // header only.
      uint32 nbytes = parent::record_size(a_version);

      nbytes += sizeof(short);  // version
      nbytes += sizeof(uint32);  // m_buf_size
      nbytes += sizeof(uint32);  // m_nev_buf_size
      nbytes += sizeof(uint32);  // m_nev
      nbytes += sizeof(uint32);  // m_last
      nbytes += sizeof(char);  // flag

      return nbytes;
    }
    bool _stream_header(buffer& a_buffer, bool a_verbose, char a_flag = 0) const
    {
      {
        uint32 l = parent::record_size(m_version);
        if ((a_buffer.length() + l) > a_buffer.size())
        {
          if (!a_buffer.expand(a_buffer.size() + l)) return false;
        }
        wbuf wb(m_out, a_buffer.byte_swap(), a_buffer.max_pos(), a_buffer.pos());
        if (!parent::to_buffer(wb, a_verbose)) return false;
      }

      if (!a_buffer.write_version(2)) return false;
      if (!a_buffer.write(m_buf_size)) return false;
      if (!a_buffer.write(m_nev_buf_size)) return false;
      if (!a_buffer.write(m_nev)) return false;
      if (!a_buffer.write(m_last)) return false;
      if (!a_buffer.write(a_flag)) return false;
      return true;
    }

  protected:

    bool m_verbose;
    buffer m_data;

  protected:

    uint32 m_nev_buf_size;  // Offset table capacity, or fixed entry width in bytes
    uint32 m_nev;  // Number of entries in basket
    uint32 m_last;  // Pointer to last used byte in basket
    int* m_entry_offset;  //[m_nev] Offset of entries in fBuffer(TKey)
    int* m_displacement;  //![m_nev] Displacement of entries in fBuffer(TKey)
};

}  // namespace wroot
}  // namespace tools

#endif
